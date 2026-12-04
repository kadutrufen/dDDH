//! Reciprocal BLAST+ alignment engine, atomic BLASTDB staging, and streaming HSP pipe.

use std::env;
use std::fs;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::fasta_parser::{write_canonical_fasta, GenomeQualityControl};
use crate::hsp_trimming::{
    resolve_overlaps, DirectionalStats, HspLengthMetric, HspRecord, TrimMode,
};
use crate::sha256_digest::sha256_str;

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
}

impl BlastConfig {
    pub fn parameter_string(&self) -> String {
        format!(
            "engine=blastn;task={};evalue={};word_size={};dust={};soft_masking={};max_target_seqs={};extra={};trim_mode={};len_metric={};min_hsp_len={}",
            self.task,
            self.expect_value,
            self.word_size
                .map(|word_len| word_len.to_string())
                .unwrap_or_else(|| "default".to_string()),
            self.dust_filter,
            self.soft_masking,
            self.max_target_seqs,
            self.extra_args.join(","),
            self.trim_mode.as_str(),
            self.length_metric.as_str(),
            self.minimum_hsp_length
        )
    }

    pub fn parameter_hash(&self) -> String {
        sha256_str(&self.parameter_string())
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
    let temp_directory = blastdb_root.join(format!(
        ".tmp.{}.{}_{}",
        &genome_qc.genome_sha256[..12],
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
        write_canonical_fasta(genome_qc, &temp_fasta_path)?;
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
        if !ready_marker_path.is_file() {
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

pub struct DirectionalRunTiming {
    pub stats: DirectionalStats,
    pub blastn_stream_milliseconds: u128,
    pub hsp_trim_milliseconds: u128,
}

/// Stream `blastn` tabular+btop output directly from stdout into greedy-with-trimming (zero raw BLAST files on disk).
pub fn stream_blastn_directional(
    query_fasta_path: &Path,
    subject_db_prefix: &Path,
    blast_config: &BlastConfig,
) -> Result<DirectionalRunTiming, String> {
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
        return Err(error_message);
    }
    if !process_output.status.success() {
        return Err(format!(
            "blastn exited with status {:?}: {}",
            process_output.status.code(),
            String::from_utf8_lossy(&process_output.stderr).trim()
        ));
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
