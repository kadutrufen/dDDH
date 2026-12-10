//! Reciprocal BLAST+ alignment engine, atomic BLASTDB staging, and streaming HSP pipe.

use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::fasta_parser::{stage_canonical_fasta_from_source, GenomeQualityControl};
use crate::hsp_trimming::{
    resolve_overlaps, DirectionalStats, HspLengthMetric, HspRecord, TrimMode,
};
use crate::sha256_digest::compute_sha256_string;

static TEMP_DIR_SEQUENCE: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct BlastConfig {
    pub blastn_binary: PathBuf,
    pub makeblastdb_binary: PathBuf,
    /// TODO_VERIFY_EMPIRICALLY_ON_GGDC3: Confirm GGDC 3.0 BLAST task & heuristic settings against
    /// Auch et al. (2010b, Stand Genomic Sci 2:142-148, Table 1), Meier-Kolthoff et al. (2013, BMC Bioinformatics 14:60),
    /// and Meier-Kolthoff et al. (2022, Nucl Acids Res 50:W210-W215).
    pub task: String,
    pub expect_value: String,
    pub word_size: Option<u32>,
    pub dust_filter: String,
    pub soft_masking: String,
    pub max_target_seqs: u64,
    pub threads_per_blast: u32,
    pub extra_args: Vec<String>,
    pub trim_mode: TrimMode,
    pub length_metric: HspLengthMetric,
    pub minimum_hsp_length: u64,
    pub hsp_cache_dir: Option<PathBuf>,
}

impl BlastConfig {
    /// Alignment-only parameter string excluding post-BLAST overlap trimming and length metrics.
    pub fn build_alignment_parameter_string(&self) -> String {
        format!(
            "engine=blastn;task={};evalue={};word_size={};dust={};soft_masking={};max_target_seqs={};extra={}",
            self.task,
            self.expect_value,
            self.word_size
                .map(|word_len| word_len.to_string())
                .unwrap_or_else(|| "default".to_string()),
            self.dust_filter,
            self.soft_masking,
            self.max_target_seqs,
            self.extra_args.join(",")
        )
    }

    pub fn compute_alignment_parameter_hash(&self) -> String {
        compute_sha256_string(&self.build_alignment_parameter_string())
    }

    pub fn build_parameter_string(&self) -> String {
        format!(
            "{};trim_mode={};len_metric={};min_hsp_len={}",
            self.build_alignment_parameter_string(),
            self.trim_mode.as_str(),
            self.length_metric.as_str(),
            self.minimum_hsp_length
        )
    }

    pub fn compute_parameter_hash(&self) -> String {
        compute_sha256_string(&self.build_parameter_string())
    }
}

pub fn resolve_tool_binary(
    cli_override: Option<&str>,
    env_variable_name: &str,
    default_binary_name: &str,
) -> Result<PathBuf, String> {
    if let Some(explicit_path) = cli_override {
        let candidate_path = PathBuf::from(explicit_path);
        if candidate_path.is_file() {
            return Ok(candidate_path);
        }
        return Err(format!("Specified binary '{}' does not exist", explicit_path));
    }
    if let Ok(env_value) = env::var(env_variable_name) {
        if !env_value.trim().is_empty() {
            let candidate_path = PathBuf::from(env_value.trim());
            if candidate_path.is_file() {
                return Ok(candidate_path);
            }
            return Err(format!(
                "Binary from env {}='{}' does not exist",
                env_variable_name, env_value
            ));
        }
    }
    if let Ok(path_env) = env::var("PATH") {
        for directory_entry in env::split_paths(&path_env) {
            let candidate_path = directory_entry.join(default_binary_name);
            if candidate_path.is_file() {
                return Ok(candidate_path);
            }
        }
    }
    if let Ok(conda_prefix) = env::var("CONDA_PREFIX") {
        let candidate_path = Path::new(&conda_prefix)
            .join("bin")
            .join(default_binary_name);
        if candidate_path.is_file() {
            return Ok(candidate_path);
        }
    }
    Err(format!(
        "Could not locate '{}' on PATH, CONDA_PREFIX, or {}. Provide --{}-bin or set {}.",
        default_binary_name, env_variable_name, default_binary_name, env_variable_name
    ))
}

pub fn query_binary_version(binary_path: &Path) -> String {
    match Command::new(binary_path).arg("-version").output() {
        Ok(command_output) if command_output.status.success() => {
            String::from_utf8_lossy(&command_output.stdout)
                .lines()
                .next()
                .unwrap_or("unknown")
                .trim()
                .to_string()
        }
        _ => "unknown".to_string(),
    }
}

#[derive(Clone, Debug)]
pub struct StagedGenome {
    pub fasta_path: PathBuf,
    pub blastdb_prefix: PathBuf,
}

/// Atomically stage canonicalized genome FASTA + makeblastdb index inside `db_root/<genome_sha256>/`.
pub fn ensure_staged_genome(
    genome_qc: &GenomeQualityControl,
    blastdb_root: &Path,
    makeblastdb_binary: &Path,
) -> Result<StagedGenome, String> {
    fs::create_dir_all(blastdb_root).map_err(|io_error| {
        format!(
            "Failed creating BLASTDB cache dir {}: {}",
            blastdb_root.display(),
            io_error
        )
    })?;

    let target_directory = blastdb_root.join(&genome_qc.genome_sha256);
    let ready_marker_path = target_directory.join(".ready");
    let staged_fasta_path = target_directory.join("genome.fna");
    let blastdb_prefix = target_directory.join("blastdb");

    if ready_marker_path.is_file() && staged_fasta_path.is_file() {
        return Ok(StagedGenome {
            fasta_path: staged_fasta_path,
            blastdb_prefix,
        });
    }

    let sequence_id = TEMP_DIR_SEQUENCE.fetch_add(1, Ordering::Relaxed);
    let hash_prefix = &genome_qc.genome_sha256[..12.min(genome_qc.genome_sha256.len())];
    let temp_directory = blastdb_root.join(format!(
        ".tmp.{}.{}_{}",
        hash_prefix,
        std::process::id(),
        sequence_id
    ));
    if temp_directory.exists() {
        let _remove_result = fs::remove_dir_all(&temp_directory);
    }
    fs::create_dir_all(&temp_directory).map_err(|io_error| {
        format!(
            "Failed creating temp staging dir {}: {}",
            temp_directory.display(),
            io_error
        )
    })?;

    let temp_fasta_path = temp_directory.join("genome.fna");
    let temp_db_prefix = temp_directory.join("blastdb");

    let build_result = (|| -> Result<(), String> {
        stage_canonical_fasta_from_source(genome_qc, &temp_fasta_path)?;
        let makedb_output = Command::new(makeblastdb_binary)
            .arg("-in")
            .arg(&temp_fasta_path)
            .arg("-dbtype")
            .arg("nucl")
            .arg("-out")
            .arg(&temp_db_prefix)
            .output()
            .map_err(|io_error| format!("Failed spawning makeblastdb: {}", io_error))?;
        if !makedb_output.status.success() {
            return Err(format!(
                "makeblastdb failed for {}: {}",
                genome_qc.label,
                String::from_utf8_lossy(&makedb_output.stderr).trim()
            ));
        }
        fs::write(temp_directory.join(".ready"), b"ok\n")
            .map_err(|io_error| format!("Failed writing .ready marker: {}", io_error))?;
        Ok(())
    })();

    if let Err(build_error) = build_result {
        let _remove_result = fs::remove_dir_all(&temp_directory);
        return Err(build_error);
    }

    if let Err(rename_error) = fs::rename(&temp_directory, &target_directory) {
        let _remove_result = fs::remove_dir_all(&temp_directory);
        if !ready_marker_path.is_file() || !staged_fasta_path.is_file() {
            return Err(format!(
                "Failed committing staged BLASTDB {} -> {}: {}",
                temp_directory.display(),
                target_directory.display(),
                rename_error
            ));
        }
    }

    Ok(StagedGenome {
        fasta_path: staged_fasta_path,
        blastdb_prefix,
    })
}

/// Atomically stage a canonicalized genome FASTA (without invoking makeblastdb) under
/// `fasta_staging_root/<genome_sha256>/genome.fna` for alignment engines like nucmer.
pub fn ensure_staged_canonical_fasta(
    genome_qc: &GenomeQualityControl,
    fasta_staging_root: &Path,
) -> Result<PathBuf, String> {
    fs::create_dir_all(fasta_staging_root).map_err(|io_error| {
        format!(
            "Failed creating canonical FASTA staging dir {}: {}",
            fasta_staging_root.display(),
            io_error
        )
    })?;

    let target_directory = fasta_staging_root.join(&genome_qc.genome_sha256);
    let ready_marker_path = target_directory.join(".ready");
    let staged_fasta_path = target_directory.join("genome.fna");

    if ready_marker_path.is_file() && staged_fasta_path.is_file() {
        return Ok(staged_fasta_path);
    }

    let sequence_id = TEMP_DIR_SEQUENCE.fetch_add(1, Ordering::Relaxed);
    let hash_prefix = &genome_qc.genome_sha256[..12.min(genome_qc.genome_sha256.len())];
    let temp_directory = fasta_staging_root.join(format!(
        ".tmp.{}.{}_{}",
        hash_prefix,
        std::process::id(),
        sequence_id
    ));
    if temp_directory.exists() {
        let _remove_result = fs::remove_dir_all(&temp_directory);
    }
    fs::create_dir_all(&temp_directory).map_err(|io_error| {
        format!(
            "Failed creating temp canonical FASTA dir {}: {}",
            temp_directory.display(),
            io_error
        )
    })?;

    let temp_fasta_path = temp_directory.join("genome.fna");
    let build_result = (|| -> Result<(), String> {
        stage_canonical_fasta_from_source(genome_qc, &temp_fasta_path)?;
        fs::write(temp_directory.join(".ready"), b"ok\n")
            .map_err(|io_error| format!("Failed writing .ready marker: {}", io_error))?;
        Ok(())
    })();

    if let Err(build_error) = build_result {
        let _remove_result = fs::remove_dir_all(&temp_directory);
        return Err(build_error);
    }

    if let Err(rename_error) = fs::rename(&temp_directory, &target_directory) {
        let _remove_result = fs::remove_dir_all(&temp_directory);
        if !ready_marker_path.is_file() || !staged_fasta_path.is_file() {
            return Err(format!(
                "Failed committing staged canonical FASTA {} -> {}: {}",
                temp_directory.display(),
                target_directory.display(),
                rename_error
            ));
        }
    }

    Ok(staged_fasta_path)
}

pub struct DirectionalRunTiming {
    pub stats: DirectionalStats,
    pub blastn_stream_milliseconds: u128,
    pub hsp_trim_milliseconds: u128,
}

/// Stream `blastn` tabular+btop output directly from stdout (or replay raw cached HSPs when
/// `--hsp-cache-dir` is enabled) into greedy-with-trimming.
pub fn stream_blastn_directional(
    query_fasta_path: &Path,
    subject_db_prefix: &Path,
    query_genome_hash: &str,
    subject_genome_hash: &str,
    blast_config: &BlastConfig,
) -> Result<DirectionalRunTiming, String> {
    let hsp_cache_target: Option<PathBuf> = blast_config.hsp_cache_dir.as_ref().map(|cache_root| {
        let alignment_hash = blast_config.compute_alignment_parameter_hash();
        let directional_key = compute_sha256_string(&format!(
            "{}->{}:{}",
            query_genome_hash, subject_genome_hash, alignment_hash
        ));
        let bucket_prefix = &directional_key[..2.min(directional_key.len())];
        cache_root
            .join(bucket_prefix)
            .join(format!("{}.hsps.tsv", directional_key))
    });

    if let Some(ref cache_file_path) = hsp_cache_target {
        if cache_file_path.is_file() {
            let cached_file = File::open(cache_file_path).map_err(|io_error| {
                format!(
                    "Failed opening cached HSP file {}: {}",
                    cache_file_path.display(),
                    io_error
                )
            })?;
            let buffered_reader = BufReader::with_capacity(256 * 1024, cached_file);
            let mut hsp_records: Vec<HspRecord> = Vec::new();
            for line_result in buffered_reader.lines() {
                let tabular_line = line_result.map_err(|io_error| {
                    format!(
                        "Failed reading cached HSP file {}: {}",
                        cache_file_path.display(),
                        io_error
                    )
                })?;
                if tabular_line.trim().is_empty() || tabular_line.starts_with('#') {
                    continue;
                }
                hsp_records.push(HspRecord::parse_tabular_line(&tabular_line)?);
            }
            let trim_timer = Instant::now();
            let directional_stats = resolve_overlaps(
                &hsp_records,
                blast_config.trim_mode,
                blast_config.length_metric,
                blast_config.minimum_hsp_length,
            )?;
            let hsp_trim_milliseconds = trim_timer.elapsed().as_millis();
            return Ok(DirectionalRunTiming {
                stats: directional_stats,
                blastn_stream_milliseconds: 0,
                hsp_trim_milliseconds,
            });
        }
    }

    let mut temp_hsp_writer: Option<(PathBuf, BufWriter<File>)> = None;
    if let Some(ref cache_file_path) = hsp_cache_target {
        if let Some(parent_directory) = cache_file_path.parent() {
            fs::create_dir_all(parent_directory).map_err(|io_error| {
                format!(
                    "Failed creating HSP cache dir {}: {}",
                    parent_directory.display(),
                    io_error
                )
            })?;
        }
        let sequence_id = TEMP_DIR_SEQUENCE.fetch_add(1, Ordering::Relaxed);
        let temp_hsp_path = cache_file_path.with_extension(format!(
            "hsps.tmp.{}_{}",
            std::process::id(),
            sequence_id
        ));
        let temp_file = File::create(&temp_hsp_path).map_err(|io_error| {
            format!(
                "Failed creating temp HSP cache file {}: {}",
                temp_hsp_path.display(),
                io_error
            )
        })?;
        temp_hsp_writer = Some((
            temp_hsp_path,
            BufWriter::with_capacity(256 * 1024, temp_file),
        ));
    }

    let blast_timer = Instant::now();
    let mut blast_command = Command::new(&blast_config.blastn_binary);
    blast_command
        .arg("-query")
        .arg(query_fasta_path)
        .arg("-db")
        .arg(subject_db_prefix)
        .arg("-task")
        .arg(&blast_config.task)
        .arg("-evalue")
        .arg(&blast_config.expect_value)
        .arg("-dust")
        .arg(&blast_config.dust_filter)
        .arg("-soft_masking")
        .arg(&blast_config.soft_masking)
        .arg("-max_target_seqs")
        .arg(blast_config.max_target_seqs.to_string())
        .arg("-num_threads")
        .arg(blast_config.threads_per_blast.to_string())
        .arg("-outfmt")
        .arg("6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident btop");

    if let Some(word_size_value) = blast_config.word_size {
        blast_command
            .arg("-word_size")
            .arg(word_size_value.to_string());
    }
    for extra_flag in &blast_config.extra_args {
        blast_command.arg(extra_flag);
    }

    let mut blast_child = blast_command
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|io_error| format!("Failed spawning blastn: {}", io_error))?;

    let child_stdout = blast_child
        .stdout
        .take()
        .ok_or_else(|| "Failed capturing blastn stdout".to_string())?;
    let buffered_reader = BufReader::with_capacity(64 * 1024, child_stdout);

    let mut hsp_records: Vec<HspRecord> = Vec::new();
    let mut parse_error: Option<String> = None;

    for line_result in buffered_reader.lines() {
        match line_result {
            Ok(tabular_line) => {
                if tabular_line.trim().is_empty() || tabular_line.starts_with('#') {
                    continue;
                }
                if let Some((_, ref mut writer_handle)) = temp_hsp_writer {
                    if let Err(io_error) = writeln!(writer_handle, "{}", tabular_line) {
                        parse_error = Some(format!("Failed writing temp HSP cache: {}", io_error));
                        break;
                    }
                }
                match HspRecord::parse_tabular_line(&tabular_line) {
                    Ok(hsp_record) => hsp_records.push(hsp_record),
                    Err(line_error) => {
                        parse_error = Some(line_error);
                        break;
                    }
                }
            }
            Err(io_error) => {
                parse_error = Some(format!("I/O error streaming blastn stdout: {}", io_error));
                break;
            }
        }
    }

    let process_output = blast_child
        .wait_with_output()
        .map_err(|io_error| format!("Failed waiting for blastn process: {}", io_error))?;

    if let Some(error_message) = parse_error {
        if let Some((temp_hsp_path, _)) = temp_hsp_writer.take() {
            let _remove_result = fs::remove_file(&temp_hsp_path);
        }
        return Err(error_message);
    }
    if !process_output.status.success() {
        if let Some((temp_hsp_path, _)) = temp_hsp_writer.take() {
            let _remove_result = fs::remove_file(&temp_hsp_path);
        }
        return Err(format!(
            "blastn exited with status {:?}: {}",
            process_output.status.code(),
            String::from_utf8_lossy(&process_output.stderr).trim()
        ));
    }

    if let (Some(ref cache_file_path), Some((temp_hsp_path, mut writer_handle))) =
        (&hsp_cache_target, temp_hsp_writer.take())
    {
        if let Err(io_error) = writer_handle.flush() {
            let _remove_result = fs::remove_file(&temp_hsp_path);
            return Err(format!("Failed flushing temp HSP cache: {}", io_error));
        }
        drop(writer_handle);
        if fs::rename(&temp_hsp_path, cache_file_path).is_err() && !cache_file_path.is_file() {
            let _remove_result = fs::remove_file(&temp_hsp_path);
            return Err(format!(
                "Failed committing HSP cache file {}",
                cache_file_path.display()
            ));
        }
        if temp_hsp_path.exists() {
            let _remove_result = fs::remove_file(&temp_hsp_path);
        }
    }

    let blastn_stream_milliseconds = blast_timer.elapsed().as_millis();
    let trim_timer = Instant::now();
    let directional_stats = resolve_overlaps(
        &hsp_records,
        blast_config.trim_mode,
        blast_config.length_metric,
        blast_config.minimum_hsp_length,
    )?;
    let hsp_trim_milliseconds = trim_timer.elapsed().as_millis();

    Ok(DirectionalRunTiming {
        stats: directional_stats,
        blastn_stream_milliseconds,
        hsp_trim_milliseconds,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn build_sample_blast_config() -> BlastConfig {
        BlastConfig {
            blastn_binary: PathBuf::from("blastn"),
            makeblastdb_binary: PathBuf::from("makeblastdb"),
            task: "blastn".to_string(),
            expect_value: "10".to_string(),
            word_size: None,
            dust_filter: "no".to_string(),
            soft_masking: "false".to_string(),
            max_target_seqs: 100_000,
            threads_per_blast: 1,
            extra_args: Vec::new(),
            trim_mode: TrimMode::BtopExact,
            length_metric: HspLengthMetric::MeanSpan,
            minimum_hsp_length: 1,
            hsp_cache_dir: None,
        }
    }

    #[test]
    fn test_alignment_parameter_hash_invariant_across_trim_and_metric() {
        let baseline_config = build_sample_blast_config();
        let mut alt_trim_config = build_sample_blast_config();
        alt_trim_config.trim_mode = TrimMode::IntervalProportional;
        alt_trim_config.length_metric = HspLengthMetric::AlignmentLength;
        alt_trim_config.minimum_hsp_length = 25;

        assert_eq!(
            baseline_config.compute_alignment_parameter_hash(),
            alt_trim_config.compute_alignment_parameter_hash()
        );
        assert_ne!(
            baseline_config.compute_parameter_hash(),
            alt_trim_config.compute_parameter_hash()
        );

        let mut alt_word_config = build_sample_blast_config();
        alt_word_config.word_size = Some(38);
        assert_ne!(
            baseline_config.compute_alignment_parameter_hash(),
            alt_word_config.compute_alignment_parameter_hash()
        );
    }

    struct ScopedTestDirectory {
        directory_path: PathBuf,
    }

    impl ScopedTestDirectory {
        fn new(prefix_label: &str) -> Self {
            let sequence_id = TEMP_DIR_SEQUENCE.fetch_add(1, Ordering::Relaxed);
            let directory_path = env::temp_dir().join(format!(
                "{}_{}_{}",
                prefix_label,
                std::process::id(),
                sequence_id
            ));
            if directory_path.exists() {
                let _remove_result = fs::remove_dir_all(&directory_path);
            }
            fs::create_dir_all(&directory_path).unwrap();
            Self { directory_path }
        }
    }

    impl Drop for ScopedTestDirectory {
        fn drop(&mut self) {
            let _remove_result = fs::remove_dir_all(&self.directory_path);
        }
    }

    fn build_synthetic_test_genomes(
        temp_directory: &Path,
        genome_count: usize,
    ) -> Vec<GenomeQualityControl> {
        let mut genome_qcs = Vec::with_capacity(genome_count);
        for genome_index in 0..genome_count {
            let fasta_path = temp_directory.join(format!("genome_{}.fna", genome_index));
            let base_cycle = match genome_index % 4 {
                0 => "ACGTACGTACGTACGT",
                1 => "GCTAGCTAGCTAGCTA",
                2 => "TTAAGGCCTTAAGGCC",
                _ => "CCGGCCGGTTAATTAA",
            };
            let fasta_content = format!(
                ">contig_0 {}\n{}{}{}\n",
                genome_index, base_cycle, base_cycle, genome_index
            );
            let sanitized_content = if genome_index == 0 {
                ">contig_0\nACGTACGTACGTACGTACGTACGT\n".to_string()
            } else if genome_index == 1 {
                ">contig_1\nTGCATGCATGCATGCATGCATGCA\n".to_string()
            } else if genome_index == 2 {
                ">contig_2\nGGGGCCCCAAAATTTTGGGGCCCC\n".to_string()
            } else if genome_index == 3 {
                ">contig_3\nAAAACCCCGGGGTTTTAAAACCCC\n".to_string()
            } else {
                let mut dynamic_seq = String::from(">contig_extra\n");
                for repeat_index in 0..(genome_index + 4) {
                    if repeat_index % 2 == 0 {
                        dynamic_seq.push_str("ACGT");
                    } else {
                        dynamic_seq.push_str("TGCA");
                    }
                }
                dynamic_seq.push('\n');
                dynamic_seq
            };
            let _unused = fasta_content;
            fs::write(&fasta_path, sanitized_content).unwrap();
            let parsed_qc = crate::fasta_parser::parse_fasta_quality_control(&fasta_path).unwrap();
            genome_qcs.push(parsed_qc);
        }
        genome_qcs
    }

    #[test]
    fn test_concurrent_same_pid_canonical_fasta_staging() {
        let test_guard = ScopedTestDirectory::new("dddh_test_concurrent_canonical");
        let staging_root = test_guard.directory_path.join("canonical_fasta");
        let genome_qcs = build_synthetic_test_genomes(&test_guard.directory_path, 5);

        let shared_genome = &genome_qcs[0];
        let mut staging_results: Vec<Result<PathBuf, String>> = Vec::new();
        let results_mutex = std::sync::Mutex::new(&mut staging_results);

        std::thread::scope(|thread_scope| {
            for worker_index in 0..8usize {
                let target_genome = if worker_index < 4 {
                    shared_genome
                } else {
                    &genome_qcs[worker_index - 3]
                };
                let staging_root_ref = &staging_root;
                let results_mutex_ref = &results_mutex;
                thread_scope.spawn(move || {
                    let stage_outcome =
                        ensure_staged_canonical_fasta(target_genome, staging_root_ref);
                    results_mutex_ref.lock().unwrap().push(stage_outcome);
                });
            }
        });

        assert_eq!(staging_results.len(), 8);
        for stage_outcome in staging_results {
            let staged_path = stage_outcome.unwrap();
            assert!(staged_path.is_file());
        }

        for genome_qc in &genome_qcs {
            let genome_directory = staging_root.join(&genome_qc.genome_sha256);
            assert!(genome_directory.join(".ready").is_file());
            assert!(genome_directory.join("genome.fna").is_file());
        }

        let leftover_temp_count = fs::read_dir(&staging_root)
            .unwrap()
            .filter_map(|entry| entry.ok())
            .filter(|entry| entry.file_name().to_string_lossy().starts_with(".tmp."))
            .count();
        assert_eq!(leftover_temp_count, 0);
    }

    #[cfg(unix)]
    #[test]
    fn test_concurrent_same_pid_blastdb_staging() {
        use std::os::unix::fs::PermissionsExt;

        let test_guard = ScopedTestDirectory::new("dddh_test_concurrent_blastdb");
        let blastdb_root = test_guard.directory_path.join("blastdb");
        let genome_qcs = build_synthetic_test_genomes(&test_guard.directory_path, 5);

        let mock_makeblastdb_path = test_guard.directory_path.join("mock_makeblastdb.sh");
        let mock_script = "#!/bin/sh\nset -eu\nout_prefix=\"\"\nin_fasta=\"\"\nwhile [ $# -gt 0 ]; do\n  case \"$1\" in\n    -in) in_fasta=\"$2\"; shift 2 ;;\n    -out) out_prefix=\"$2\"; shift 2 ;;\n    *) shift ;;\n  esac\ndone\ntest -f \"${in_fasta}\"\nprintf \"nhr\" > \"${out_prefix}.nhr\"\nprintf \"nin\" > \"${out_prefix}.nin\"\nprintf \"nsq\" > \"${out_prefix}.nsq\"\n";
        fs::write(&mock_makeblastdb_path, mock_script).unwrap();
        let mut script_perms = fs::metadata(&mock_makeblastdb_path).unwrap().permissions();
        script_perms.set_mode(0o755);
        fs::set_permissions(&mock_makeblastdb_path, script_perms).unwrap();

        let shared_genome = &genome_qcs[0];
        let mut staging_results: Vec<Result<StagedGenome, String>> = Vec::new();
        let results_mutex = std::sync::Mutex::new(&mut staging_results);

        std::thread::scope(|thread_scope| {
            for worker_index in 0..8usize {
                let target_genome = if worker_index < 4 {
                    shared_genome
                } else {
                    &genome_qcs[worker_index - 3]
                };
                let blastdb_root_ref = &blastdb_root;
                let mock_binary_reference = &mock_makeblastdb_path;
                let results_mutex_ref = &results_mutex;
                thread_scope.spawn(move || {
                    let stage_outcome =
                        ensure_staged_genome(target_genome, blastdb_root_ref, mock_binary_reference);
                    results_mutex_ref.lock().unwrap().push(stage_outcome);
                });
            }
        });

        assert_eq!(staging_results.len(), 8);
        for stage_outcome in staging_results {
            let staged_genome = stage_outcome.unwrap();
            assert!(staged_genome.fasta_path.is_file());
            assert!(staged_genome.blastdb_prefix.with_extension("nsq").is_file());
        }

        for genome_qc in &genome_qcs {
            let genome_directory = blastdb_root.join(&genome_qc.genome_sha256);
            assert!(genome_directory.join(".ready").is_file());
            assert!(genome_directory.join("genome.fna").is_file());
            assert!(genome_directory.join("blastdb.nsq").is_file());
        }

        let leftover_temp_count = fs::read_dir(&blastdb_root)
            .unwrap()
            .filter_map(|entry| entry.ok())
            .filter(|entry| entry.file_name().to_string_lossy().starts_with(".tmp."))
            .count();
        assert_eq!(leftover_temp_count, 0);
    }
}
