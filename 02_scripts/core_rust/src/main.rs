//! dddh-core CLI: pair, query, all-vs-all, batch, and parse-hsps.

mod blast_aligner;
mod calibration;
mod fasta_parser;
mod hsp_trimming;
mod mummer_aligner;
mod output_manifest;
mod pair_cache;
mod sha256_digest;
mod skani_prefilter;

use std::collections::{BTreeMap, HashMap};
use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;
use std::thread;
use std::time::Instant;

use blast_aligner::{
    ensure_staged_canonical_fasta, ensure_staged_genome, query_binary_version, resolve_tool_binary,
    stream_blastn_directional, BlastConfig, StagedGenome,
};
use fasta_parser::{parse_fasta_quality_control, compute_unordered_pair_id, GenomeQualityControl};
use hsp_trimming::{
    compute_gbdp_bootstrap, compute_gbdp_distances, resolve_overlaps, HspLengthMetric, HspRecord,
    TrimMode,
};
use mummer_aligner::{query_nucmer_version, run_nucmer_directional, MummerConfig};
use output_manifest::{
    evaluate_qc_flags, write_run_manifest, write_symmetric_matrix, write_tsv_results,
    ManifestEngineConfig, PairOutputRow, QualityControlThresholds, RunTimings,
};
use pair_cache::{read_pair_cache, write_pair_cache, CachedPairRecord};
use skani_prefilter::{
    classify_prefilter_status, compute_skani_pairwise, query_skani_version, SkaniPairHit,
};

struct TempDirGuard {
    directory_path: PathBuf,
}

impl TempDirGuard {
    fn new(directory_prefix: &str) -> Result<Self, String> {
        let temp_root = env::temp_dir().join(format!("{}_{}", directory_prefix, process::id()));
        if temp_root.exists() {
            let _remove_result = fs::remove_dir_all(&temp_root);
        }
        fs::create_dir_all(&temp_root).map_err(|io_error| {
            format!(
                "Failed creating temp workdir {}: {}",
                temp_root.display(),
                io_error
            )
        })?;
        Ok(Self {
            directory_path: temp_root,
        })
    }
}

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _remove_result = fs::remove_dir_all(&self.directory_path);
    }
}

fn is_fasta_file(candidate_path: &Path) -> bool {
    let lowercase_path = candidate_path.to_string_lossy().to_ascii_lowercase();
    lowercase_path.ends_with(".fa")
        || lowercase_path.ends_with(".fna")
        || lowercase_path.ends_with(".fasta")
        || lowercase_path.ends_with(".fas")
        || lowercase_path.ends_with(".fa.gz")
        || lowercase_path.ends_with(".fna.gz")
        || lowercase_path.ends_with(".fasta.gz")
        || lowercase_path.ends_with(".fas.gz")
}

fn resolve_input_list(input_spec_path: &Path) -> Result<Vec<PathBuf>, String> {
    if input_spec_path.is_dir() {
        let mut fasta_files: Vec<PathBuf> = fs::read_dir(input_spec_path)
            .map_err(|io_error| {
                format!(
                    "Failed reading directory {}: {}",
                    input_spec_path.display(),
                    io_error
                )
            })?
            .filter_map(|dir_entry| dir_entry.ok().map(|entry| entry.path()))
            .filter(|entry_path| entry_path.is_file() && is_fasta_file(entry_path))
            .collect();
        fasta_files.sort();
        if fasta_files.is_empty() {
            return Err(format!(
                "No FASTA files found in directory {}",
                input_spec_path.display()
            ));
        }
        return Ok(fasta_files);
    }
    if input_spec_path.is_file() {
        let list_text = fs::read_to_string(input_spec_path).map_err(|io_error| {
            format!(
                "Failed reading list file {}: {}",
                input_spec_path.display(),
                io_error
            )
        })?;
        let base_directory = input_spec_path.parent().unwrap_or_else(|| Path::new("."));
        let mut fasta_files = Vec::new();
        for (line_index, raw_line) in list_text.lines().enumerate() {
            let trimmed_line = raw_line.trim();
            if trimmed_line.is_empty() || trimmed_line.starts_with('#') {
                continue;
            }
            let raw_path = PathBuf::from(trimmed_line);
            let resolved_path = if raw_path.is_absolute() || raw_path.exists() {
                raw_path
            } else {
                base_directory.join(raw_path)
            };
            if !resolved_path.is_file() {
                return Err(format!(
                    "List {} line {}: FASTA '{}' not found",
                    input_spec_path.display(),
                    line_index + 1,
                    resolved_path.display()
                ));
            }
            fasta_files.push(resolved_path);
        }
        if fasta_files.is_empty() {
            return Err(format!(
                "List file {} contains no FASTA paths",
                input_spec_path.display()
            ));
        }
        return Ok(fasta_files);
    }
    Err(format!(
        "Input target '{}' does not exist",
        input_spec_path.display()
    ))
}

fn read_batch_manifest(manifest_path: &Path) -> Result<Vec<(PathBuf, PathBuf)>, String> {
    let manifest_text = fs::read_to_string(manifest_path).map_err(|io_error| {
        format!(
            "Failed reading batch manifest {}: {}",
            manifest_path.display(),
            io_error
        )
    })?;
    let base_directory = manifest_path.parent().unwrap_or_else(|| Path::new("."));
    let mut pair_paths = Vec::new();
    for (line_index, raw_line) in manifest_text.lines().enumerate() {
        let trimmed_line = raw_line.trim();
        if trimmed_line.is_empty() || trimmed_line.starts_with('#') {
            continue;
        }
        let columns: Vec<&str> = trimmed_line.split('\t').collect();
        if columns.len() < 2 {
            return Err(format!(
                "Batch manifest {} line {}: expected 2 tab-separated columns",
                manifest_path.display(),
                line_index + 1
            ));
        }
        if line_index == 0
            && (columns[0].eq_ignore_ascii_case("fasta_a")
                || columns[0].eq_ignore_ascii_case("query_fasta")
                || columns[0].eq_ignore_ascii_case("query"))
        {
            continue;
        }
        let resolve_relative = |raw_field: &str| -> PathBuf {
            let candidate_path = PathBuf::from(raw_field.trim());
            if candidate_path.is_absolute() || candidate_path.exists() {
                candidate_path
            } else {
                base_directory.join(candidate_path)
            }
        };
        let query_path = resolve_relative(columns[0]);
        let reference_path = resolve_relative(columns[1]);
        if !query_path.is_file() || !reference_path.is_file() {
            return Err(format!(
                "Batch manifest {} line {}: missing FASTA ('{}' or '{}')",
                manifest_path.display(),
                line_index + 1,
                query_path.display(),
                reference_path.display()
            ));
        }
        pair_paths.push((query_path, reference_path));
    }
    if pair_paths.is_empty() {
        return Err(format!(
            "Batch manifest {} has zero pairs",
            manifest_path.display()
        ));
    }
    Ok(pair_paths)
}

#[derive(Clone)]
struct IndexedGenome {
    quality_control: GenomeQualityControl,
    staged_genome: Option<StagedGenome>,
    staged_canonical_fasta: Option<PathBuf>,
}

#[derive(Clone, Debug)]
enum AlignmentBackend {
    Blast(BlastConfig),
    Nucmer(MummerConfig),
}

impl AlignmentBackend {
    fn format_engine_tag(&self) -> String {
        match self {
            AlignmentBackend::Blast(blast_config) => format!("blastn:{}", blast_config.task),
            AlignmentBackend::Nucmer(_mummer_config) => "nucmer:maxmatch".to_string(),
        }
    }

    fn resolve_effective_trim_mode_label(&self) -> &'static str {
        match self {
            AlignmentBackend::Blast(blast_config) => blast_config.trim_mode.as_str(),
            AlignmentBackend::Nucmer(mummer_config) => mummer_config.resolve_effective_trim_mode().as_str(),
        }
    }

    fn compute_parameter_hash(&self) -> String {
        match self {
            AlignmentBackend::Blast(blast_config) => blast_config.compute_parameter_hash(),
            AlignmentBackend::Nucmer(mummer_config) => mummer_config.compute_parameter_hash(),
        }
    }

    fn as_manifest_config(&self) -> ManifestEngineConfig<'_> {
        match self {
            AlignmentBackend::Blast(blast_config) => ManifestEngineConfig::Blast(blast_config),
            AlignmentBackend::Nucmer(mummer_config) => ManifestEngineConfig::Nucmer(mummer_config),
        }
    }
}

struct PairWorkerOutput {
    pair_identifier: String,
    cached_record: CachedPairRecord,
    elapsed_milliseconds: u128,
    align_milliseconds: u128,
    trim_milliseconds: u128,
    bootstrap_milliseconds: u128,
}

#[derive(Clone, Debug)]
struct SkaniConfig {
    enabled: bool,
    prefilter_ani_cutoff: f64,
    prefilter_af_cutoff: f64,
    skani_binary: Option<PathBuf>,
}

struct PairTaskSpec {
    pair_identifier: String,
    canonical_query_path: PathBuf,
    canonical_reference_path: PathBuf,
    query_hash: String,
    reference_hash: String,
}

fn build_output_row(
    query_qc: &GenomeQualityControl,
    reference_qc: &GenomeQualityControl,
    cached_record: &CachedPairRecord,
    cache_hit: bool,
    elapsed_milliseconds: u128,
    skani_hit: Option<&SkaniPairHit>,
    qc_thresholds: &QualityControlThresholds,
) -> PairOutputRow {
    let (coverage_query, coverage_ref) = if query_qc.genome_sha256 == cached_record.first_genome_hash
    {
        (
            cached_record.first_genome_coverage,
            cached_record.second_genome_coverage,
        )
    } else {
        (
            cached_record.second_genome_coverage,
            cached_record.first_genome_coverage,
        )
    };
    let status_label = "OK".to_string();
    let skani_ani = skani_hit.map(|hit_record| hit_record.ani_percent);
    let skani_af_query = skani_hit.map(|hit_record| hit_record.aligned_fraction_query);
    let skani_af_ref = skani_hit.map(|hit_record| hit_record.aligned_fraction_reference);
    let qc_flags = evaluate_qc_flags(
        &status_label,
        query_qc.total_length,
        reference_qc.total_length,
        cached_record.delta_gc_percent,
        Some(cached_record.mean_coverage),
        Some(cached_record.total_trimmed_length),
        skani_ani,
        skani_af_query,
        skani_af_ref,
        qc_thresholds,
    );

    PairOutputRow {
        pair_identifier: cached_record.pair_identifier.clone(),
        query_label: query_qc.label.clone(),
        ref_label: reference_qc.label.clone(),
        hash_query: query_qc.genome_sha256.clone(),
        hash_ref: reference_qc.genome_sha256.clone(),
        len_query: query_qc.total_length,
        len_ref: reference_qc.total_length,
        contigs_query: query_qc.contig_count,
        contigs_ref: reference_qc.contig_count,
        gc_query: query_qc.gc_percentage,
        gc_ref: reference_qc.gc_percentage,
        delta_gc: cached_record.delta_gc_percent,
        distance_d0: Some(cached_record.distance_d0),
        distance_d4: Some(cached_record.distance_d4),
        distance_d6: Some(cached_record.distance_d6),
        raw_hsp_count: Some(cached_record.raw_hsp_count),
        trimmed_hsp_count: Some(cached_record.trimmed_hsp_count),
        hsp_length_sum: Some(cached_record.total_trimmed_length),
        identity_sum: Some(cached_record.total_identical_bases),
        coverage_query: Some(coverage_query),
        coverage_ref: Some(coverage_ref),
        mean_coverage: Some(cached_record.mean_coverage),
        hsp_identity_percentage: Some(cached_record.hsp_identity_percentage),
        alignment_engine: cached_record.alignment_engine.clone(),
        trim_mode: cached_record.trim_mode.clone(),
        parameter_hash: cached_record.parameter_hash.clone(),
        cache_hit,
        status: status_label,
        qc_flags,
        elapsed_milliseconds,
        skani_ani,
        skani_af_query,
        skani_af_ref,
        bootstrap_metrics: cached_record.bootstrap_metrics,
    }
}

fn build_prefiltered_row(
    pair_identifier: &str,
    prefilter_status: &str,
    query_qc: &GenomeQualityControl,
    reference_qc: &GenomeQualityControl,
    alignment_backend: &AlignmentBackend,
    skani_hit: Option<&SkaniPairHit>,
    qc_thresholds: &QualityControlThresholds,
) -> PairOutputRow {
    let delta_gc = (query_qc.gc_percentage - reference_qc.gc_percentage).abs();
    let skani_ani = skani_hit.map(|hit_record| hit_record.ani_percent);
    let skani_af_query = skani_hit.map(|hit_record| hit_record.aligned_fraction_query);
    let skani_af_ref = skani_hit.map(|hit_record| hit_record.aligned_fraction_reference);
    let qc_flags = evaluate_qc_flags(
        prefilter_status,
        query_qc.total_length,
        reference_qc.total_length,
        delta_gc,
        None,
        None,
        skani_ani,
        skani_af_query,
        skani_af_ref,
        qc_thresholds,
    );

    PairOutputRow {
        pair_identifier: pair_identifier.to_string(),
        query_label: query_qc.label.clone(),
        ref_label: reference_qc.label.clone(),
        hash_query: query_qc.genome_sha256.clone(),
        hash_ref: reference_qc.genome_sha256.clone(),
        len_query: query_qc.total_length,
        len_ref: reference_qc.total_length,
        contigs_query: query_qc.contig_count,
        contigs_ref: reference_qc.contig_count,
        gc_query: query_qc.gc_percentage,
        gc_ref: reference_qc.gc_percentage,
        delta_gc,
        distance_d0: None,
        distance_d4: None,
        distance_d6: None,
        raw_hsp_count: None,
        trimmed_hsp_count: None,
        hsp_length_sum: None,
        identity_sum: None,
        coverage_query: None,
        coverage_ref: None,
        mean_coverage: None,
        hsp_identity_percentage: None,
        alignment_engine: alignment_backend.format_engine_tag(),
        trim_mode: alignment_backend.resolve_effective_trim_mode_label().to_string(),
        parameter_hash: alignment_backend.compute_parameter_hash(),
        cache_hit: false,
        status: prefilter_status.to_string(),
        qc_flags,
        elapsed_milliseconds: 0,
        skani_ani,
        skani_af_query,
        skani_af_ref,
        bootstrap_metrics: None,
    }
}

/// Order uncached pair alignment tasks Longest-Processing-Time-first (LPT) so large genomes
/// dispatch first across the worker pool and tail latency is minimized.
fn sort_task_queue_lpt<LenLookup>(
    task_queue: &mut [(String, String, String)],
    genome_length_lookup: LenLookup,
) where
    LenLookup: Fn(&str) -> u64,
{
    task_queue.sort_by(|left_task, right_task| {
        let left_first_length = genome_length_lookup(&left_task.1) as u128;
        let left_second_length = genome_length_lookup(&left_task.2) as u128;
        let left_sum_length = left_first_length + left_second_length;
        let left_max_length = left_first_length.max(left_second_length);

        let right_first_length = genome_length_lookup(&right_task.1) as u128;
        let right_second_length = genome_length_lookup(&right_task.2) as u128;
        let right_sum_length = right_first_length + right_second_length;
        let right_max_length = right_first_length.max(right_second_length);

        right_sum_length
            .cmp(&left_sum_length)
            .then_with(|| right_max_length.cmp(&left_max_length))
            .then_with(|| left_task.0.cmp(&right_task.0))
    });
}

fn evaluate_pairs(
    pair_specs: &[(PathBuf, PathBuf)],
    cache_directory: &Path,
    use_cache: bool,
    worker_jobs: usize,
    bootstrap_replicates: usize,
    alignment_backend: &AlignmentBackend,
    skani_config: &SkaniConfig,
    qc_thresholds: &QualityControlThresholds,
) -> Result<(Vec<GenomeQualityControl>, Vec<PairOutputRow>, RunTimings), String> {
    let mut run_timings = RunTimings::default();
    let qc_timer = Instant::now();

    let mut path_to_qc: BTreeMap<PathBuf, GenomeQualityControl> = BTreeMap::new();
    for (query_path, reference_path) in pair_specs {
        for input_path in [query_path, reference_path] {
            let canonical_path =
                fs::canonicalize(input_path).unwrap_or_else(|_| input_path.clone());
            if !path_to_qc.contains_key(&canonical_path) {
                let genome_qc = parse_fasta_quality_control(input_path)?;
                path_to_qc.insert(canonical_path, genome_qc);
            }
        }
    }
    run_timings.fasta_qc_milliseconds = qc_timer.elapsed().as_millis();

    let mut hash_to_genome: BTreeMap<String, IndexedGenome> = BTreeMap::new();
    let mut pair_tasks: Vec<PairTaskSpec> = Vec::with_capacity(pair_specs.len());
    for (query_path, reference_path) in pair_specs {
        let canonical_query_path =
            fs::canonicalize(query_path).unwrap_or_else(|_| query_path.clone());
        let canonical_reference_path =
            fs::canonicalize(reference_path).unwrap_or_else(|_| reference_path.clone());
        let query_qc = path_to_qc.get(&canonical_query_path).unwrap();
        let reference_qc = path_to_qc.get(&canonical_reference_path).unwrap();
        let pair_identifier =
            compute_unordered_pair_id(&query_qc.genome_sha256, &reference_qc.genome_sha256);
        pair_tasks.push(PairTaskSpec {
            pair_identifier,
            canonical_query_path,
            canonical_reference_path,
            query_hash: query_qc.genome_sha256.clone(),
            reference_hash: reference_qc.genome_sha256.clone(),
        });
        hash_to_genome
            .entry(query_qc.genome_sha256.clone())
            .or_insert_with(|| IndexedGenome {
                quality_control: query_qc.clone(),
                staged_genome: None,
                staged_canonical_fasta: None,
            });
        hash_to_genome
            .entry(reference_qc.genome_sha256.clone())
            .or_insert_with(|| IndexedGenome {
                quality_control: reference_qc.clone(),
                staged_genome: None,
                staged_canonical_fasta: None,
            });
    }

    let skani_hits_map: HashMap<(String, String), SkaniPairHit> = if skani_config.enabled
        || skani_config.prefilter_ani_cutoff > 0.0
        || skani_config.prefilter_af_cutoff > 0.0
    {
        let skani_timer = Instant::now();
        let skani_binary = skani_config
            .skani_binary
            .as_ref()
            .ok_or("skani binary not resolved")?;
        let skani_temp_guard = TempDirGuard::new("dddh_skani")?;
        let unique_genome_qcs: Vec<&GenomeQualityControl> = hash_to_genome
            .values()
            .map(|indexed_genome| &indexed_genome.quality_control)
            .collect();
        let computed_hits = compute_skani_pairwise(
            skani_binary,
            &unique_genome_qcs,
            &skani_temp_guard.directory_path,
            worker_jobs,
            skani_config.prefilter_ani_cutoff,
        )?;
        run_timings.skani_milliseconds = skani_timer.elapsed().as_millis();
        computed_hits
    } else {
        HashMap::new()
    };

    let parameter_hash = alignment_backend.compute_parameter_hash();

    let mut uncached_tasks: BTreeMap<String, (String, String)> = BTreeMap::new();
    let mut cached_results: HashMap<String, (CachedPairRecord, bool)> = HashMap::new();
    let mut prefiltered_pair_statuses: HashMap<String, &'static str> = HashMap::new();

    for pair_task in &pair_tasks {
        if cached_results.contains_key(&pair_task.pair_identifier)
            || uncached_tasks.contains_key(&pair_task.pair_identifier)
            || prefiltered_pair_statuses.contains_key(&pair_task.pair_identifier)
        {
            continue;
        }
        let skani_hit_option =
            skani_hits_map.get(&(pair_task.query_hash.clone(), pair_task.reference_hash.clone()));
        if let Some(prefilter_status) = classify_prefilter_status(
            pair_task.query_hash == pair_task.reference_hash,
            skani_config.prefilter_ani_cutoff,
            skani_config.prefilter_af_cutoff,
            skani_hit_option,
        ) {
            prefiltered_pair_statuses.insert(pair_task.pair_identifier.clone(), prefilter_status);
            continue;
        }
        if use_cache {
            if let Some(cached_record) = read_pair_cache(
                cache_directory,
                &pair_task.pair_identifier,
                &parameter_hash,
                bootstrap_replicates,
            ) {
                cached_results.insert(pair_task.pair_identifier.clone(), (cached_record, true));
                continue;
            }
        }
        let (first_hash, second_hash) = if pair_task.query_hash <= pair_task.reference_hash {
            (
                pair_task.query_hash.clone(),
                pair_task.reference_hash.clone(),
            )
        } else {
            (
                pair_task.reference_hash.clone(),
                pair_task.query_hash.clone(),
            )
        };
        uncached_tasks.insert(pair_task.pair_identifier.clone(), (first_hash, second_hash));
    }

    let nocache_temp_guard = if !use_cache && !uncached_tasks.is_empty() {
        Some(TempDirGuard::new("dddh_nocache")?)
    } else {
        None
    };

    let blastdb_root = match &nocache_temp_guard {
        Some(temp_guard) => temp_guard.directory_path.join("blastdb"),
        None => cache_directory.join("blastdb"),
    };
    let canonical_fasta_root = match &nocache_temp_guard {
        Some(temp_guard) => temp_guard.directory_path.join("canonical_fasta"),
        None => cache_directory.join("canonical_fasta"),
    };

    if !uncached_tasks.is_empty() {
        let staging_timer = Instant::now();
        let mut required_hashes: BTreeMap<String, ()> = BTreeMap::new();
        for (first_hash, second_hash) in uncached_tasks.values() {
            required_hashes.insert(first_hash.clone(), ());
            required_hashes.insert(second_hash.clone(), ());
        }
        let required_hash_list: Vec<String> = required_hashes
            .into_keys()
            .filter(|genome_hash| hash_to_genome.contains_key(genome_hash))
            .collect();

        if !required_hash_list.is_empty() {
            match alignment_backend {
                AlignmentBackend::Blast(_) => {
                    fs::create_dir_all(&blastdb_root).map_err(|io_error| {
                        format!(
                            "Failed creating BLASTDB staging dir {}: {}",
                            blastdb_root.display(),
                            io_error
                        )
                    })?;
                }
                AlignmentBackend::Nucmer(_) => {
                    fs::create_dir_all(&canonical_fasta_root).map_err(|io_error| {
                        format!(
                            "Failed creating canonical FASTA staging dir {}: {}",
                            canonical_fasta_root.display(),
                            io_error
                        )
                    })?;
                }
            }

            let staging_workers = worker_jobs.max(1).min(required_hash_list.len());
            let next_stage_cursor = AtomicUsize::new(0);
            let staged_outputs_mutex: Mutex<
                Vec<(String, Option<StagedGenome>, Option<PathBuf>)>,
            > = Mutex::new(Vec::with_capacity(required_hash_list.len()));
            let staging_error_mutex: Mutex<Option<String>> = Mutex::new(None);

            thread::scope(|thread_scope| {
                for _staging_worker_index in 0..staging_workers {
                    thread_scope.spawn(|| loop {
                        if staging_error_mutex.lock().unwrap().is_some() {
                            break;
                        }
                        let stage_index = next_stage_cursor.fetch_add(1, Ordering::Relaxed);
                        if stage_index >= required_hash_list.len() {
                            break;
                        }
                        let genome_hash = &required_hash_list[stage_index];
                        let genome_qc = &hash_to_genome[genome_hash].quality_control;
                        let stage_result = match alignment_backend {
                            AlignmentBackend::Blast(blast_config) => ensure_staged_genome(
                                genome_qc,
                                &blastdb_root,
                                &blast_config.makeblastdb_binary,
                            )
                            .map(|staged_genome| (Some(staged_genome), None)),
                            AlignmentBackend::Nucmer(_mummer_config) => {
                                ensure_staged_canonical_fasta(genome_qc, &canonical_fasta_root)
                                    .map(|staged_fasta| (None, Some(staged_fasta)))
                            }
                        };

                        match stage_result {
                            Ok((staged_genome, staged_fasta)) => {
                                staged_outputs_mutex.lock().unwrap().push((
                                    genome_hash.clone(),
                                    staged_genome,
                                    staged_fasta,
                                ));
                            }
                            Err(stage_error) => {
                                let mut error_guard = staging_error_mutex.lock().unwrap();
                                if error_guard.is_none() {
                                    *error_guard = Some(stage_error);
                                }
                                break;
                            }
                        }
                    });
                }
            });

            if let Some(stage_error) = staging_error_mutex.into_inner().unwrap() {
                return Err(stage_error);
            }

            for (genome_hash, staged_genome, staged_fasta) in
                staged_outputs_mutex.into_inner().unwrap()
            {
                if let Some(indexed_entry) = hash_to_genome.get_mut(&genome_hash) {
                    indexed_entry.staged_genome = staged_genome;
                    indexed_entry.staged_canonical_fasta = staged_fasta;
                }
            }
        }
        run_timings.makedb_milliseconds = staging_timer.elapsed().as_millis();
    }

    let mut task_queue: Vec<(String, String, String)> = uncached_tasks
        .into_iter()
        .map(|(pair_identifier, (first_hash, second_hash))| {
            (pair_identifier, first_hash, second_hash)
        })
        .collect();
    sort_task_queue_lpt(&mut task_queue, |genome_hash| {
        hash_to_genome
            .get(genome_hash)
            .map(|indexed_entry| indexed_entry.quality_control.total_length)
            .unwrap_or(0)
    });

    if !task_queue.is_empty() {
        let active_workers = worker_jobs.max(1).min(task_queue.len());
        let next_task_cursor = AtomicUsize::new(0);
        let results_mutex: Mutex<Vec<PairWorkerOutput>> = Mutex::new(Vec::new());
        let error_mutex: Mutex<Option<String>> = Mutex::new(None);
        let engine_tag = alignment_backend.format_engine_tag();
        let trim_mode_tag = alignment_backend.resolve_effective_trim_mode_label().to_string();

        thread::scope(|thread_scope| {
            for _worker_index in 0..active_workers {
                thread_scope.spawn(|| loop {
                    if error_mutex.lock().unwrap().is_some() {
                        break;
                    }
                    let task_index = next_task_cursor.fetch_add(1, Ordering::Relaxed);
                    if task_index >= task_queue.len() {
                        break;
                    }
                    let (ref pair_identifier, ref first_hash, ref second_hash) =
                        task_queue[task_index];
                    let first_genome = &hash_to_genome[first_hash];
                    let second_genome = &hash_to_genome[second_hash];

                    let pair_timer = Instant::now();
                    let pair_result =
                        (|| -> Result<(CachedPairRecord, u128, u128, u128), String> {
                            let (forward_run, reverse_run) = match alignment_backend {
                                AlignmentBackend::Blast(blast_config) => {
                                    let staged_first_genome =
                                        first_genome.staged_genome.as_ref().unwrap();
                                    let staged_second_genome =
                                        second_genome.staged_genome.as_ref().unwrap();
                                    let forward_exec = stream_blastn_directional(
                                        &staged_first_genome.fasta_path,
                                        &staged_second_genome.blastdb_prefix,
                                        &first_genome.quality_control.genome_sha256,
                                        &second_genome.quality_control.genome_sha256,
                                        blast_config,
                                    )?;
                                    let reverse_exec = stream_blastn_directional(
                                        &staged_second_genome.fasta_path,
                                        &staged_first_genome.blastdb_prefix,
                                        &second_genome.quality_control.genome_sha256,
                                        &first_genome.quality_control.genome_sha256,
                                        blast_config,
                                    )?;
                                    (forward_exec, reverse_exec)
                                }
                                AlignmentBackend::Nucmer(mummer_config) => {
                                    let first_canonical_fasta =
                                        first_genome.staged_canonical_fasta.as_ref().unwrap();
                                    let second_canonical_fasta =
                                        second_genome.staged_canonical_fasta.as_ref().unwrap();
                                    let forward_exec = run_nucmer_directional(
                                        first_canonical_fasta,
                                        second_canonical_fasta,
                                        mummer_config,
                                    )?;
                                    let reverse_exec = run_nucmer_directional(
                                        second_canonical_fasta,
                                        first_canonical_fasta,
                                        mummer_config,
                                    )?;
                                    (forward_exec, reverse_exec)
                                }
                            };

                            let gbdp_metrics = compute_gbdp_distances(
                                first_genome.quality_control.total_length,
                                second_genome.quality_control.total_length,
                                &forward_run.stats,
                                &reverse_run.stats,
                            );

                            let mut bootstrap_milliseconds = 0u128;
                            let bootstrap_metrics = if bootstrap_replicates > 0 {
                                let bootstrap_timer = Instant::now();
                                let computed_bootstrap = compute_gbdp_bootstrap(
                                    first_genome.quality_control.total_length,
                                    second_genome.quality_control.total_length,
                                    &forward_run.stats,
                                    &reverse_run.stats,
                                    pair_identifier,
                                    bootstrap_replicates,
                                    &gbdp_metrics,
                                );
                                bootstrap_milliseconds = bootstrap_timer.elapsed().as_millis();
                                Some(computed_bootstrap)
                            } else {
                                None
                            };

                            let delta_gc_percent = (first_genome.quality_control.gc_percentage
                                - second_genome.quality_control.gc_percentage)
                                .abs();
                            let cached_record = CachedPairRecord {
                                pair_identifier: pair_identifier.clone(),
                                parameter_hash: parameter_hash.clone(),
                                first_genome_hash: first_genome
                                    .quality_control
                                    .genome_sha256
                                    .clone(),
                                second_genome_hash: second_genome
                                    .quality_control
                                    .genome_sha256
                                    .clone(),
                                distance_d0: gbdp_metrics.distance_d0,
                                distance_d4: gbdp_metrics.distance_d4,
                                distance_d6: gbdp_metrics.distance_d6,
                                total_trimmed_length: gbdp_metrics.total_trimmed_length,
                                total_identical_bases: gbdp_metrics.total_identical_bases,
                                raw_hsp_count: gbdp_metrics.raw_hsp_count,
                                trimmed_hsp_count: gbdp_metrics.trimmed_hsp_count,
                                first_genome_coverage: gbdp_metrics.first_genome_coverage,
                                second_genome_coverage: gbdp_metrics.second_genome_coverage,
                                mean_coverage: gbdp_metrics.mean_coverage,
                                hsp_identity_percentage: gbdp_metrics.hsp_identity_percentage,
                                delta_gc_percent,
                                alignment_engine: engine_tag.clone(),
                                trim_mode: trim_mode_tag.clone(),
                                bootstrap_replicates,
                                bootstrap_metrics,
                            };
                            if use_cache {
                                write_pair_cache(cache_directory, &cached_record)?;
                            }
                            Ok((
                                cached_record,
                                forward_run.blastn_stream_milliseconds
                                    + reverse_run.blastn_stream_milliseconds,
                                forward_run.hsp_trim_milliseconds
                                    + reverse_run.hsp_trim_milliseconds,
                                bootstrap_milliseconds,
                            ))
                        })();

                    match pair_result {
                        Ok((
                            cached_record,
                            align_milliseconds,
                            trim_milliseconds,
                            bootstrap_milliseconds,
                        )) => {
                            let elapsed_milliseconds = pair_timer.elapsed().as_millis();
                            results_mutex.lock().unwrap().push(PairWorkerOutput {
                                pair_identifier: pair_identifier.clone(),
                                cached_record,
                                elapsed_milliseconds,
                                align_milliseconds,
                                trim_milliseconds,
                                bootstrap_milliseconds,
                            });
                        }
                        Err(worker_error) => {
                            let mut error_guard = error_mutex.lock().unwrap();
                            if error_guard.is_none() {
                                *error_guard = Some(worker_error);
                            }
                            break;
                        }
                    }
                });
            }
        });

        if let Some(worker_error) = error_mutex.into_inner().unwrap() {
            return Err(worker_error);
        }

        let mut pair_elapsed_map: HashMap<String, u128> = HashMap::new();
        for worker_output in results_mutex.into_inner().unwrap() {
            pair_elapsed_map.insert(
                worker_output.pair_identifier.clone(),
                worker_output.elapsed_milliseconds,
            );
            run_timings.blastn_stream_milliseconds += worker_output.align_milliseconds;
            run_timings.hsp_trim_milliseconds += worker_output.trim_milliseconds;
            run_timings.bootstrap_milliseconds += worker_output.bootstrap_milliseconds;
            cached_results.insert(
                worker_output.pair_identifier,
                (worker_output.cached_record, false),
            );
        }

        let mut output_rows = Vec::with_capacity(pair_tasks.len());
        for pair_task in pair_tasks {
            let query_qc = &path_to_qc[&pair_task.canonical_query_path];
            let reference_qc = &path_to_qc[&pair_task.canonical_reference_path];
            let skani_hit = skani_hits_map.get(&(pair_task.query_hash, pair_task.reference_hash));
            if let Some(&prefilter_status) = prefiltered_pair_statuses.get(&pair_task.pair_identifier)
            {
                output_rows.push(build_prefiltered_row(
                    &pair_task.pair_identifier,
                    prefilter_status,
                    query_qc,
                    reference_qc,
                    alignment_backend,
                    skani_hit,
                    qc_thresholds,
                ));
            } else {
                let (ref cached_record, cache_hit) = cached_results[&pair_task.pair_identifier];
                let elapsed_milliseconds = if cache_hit {
                    0
                } else {
                    *pair_elapsed_map.get(&pair_task.pair_identifier).unwrap_or(&0)
                };
                output_rows.push(build_output_row(
                    query_qc,
                    reference_qc,
                    cached_record,
                    cache_hit,
                    elapsed_milliseconds,
                    skani_hit,
                    qc_thresholds,
                ));
            }
        }
        let genomes_output: Vec<GenomeQualityControl> = path_to_qc.into_values().collect();
        return Ok((genomes_output, output_rows, run_timings));
    }

    let mut output_rows = Vec::with_capacity(pair_tasks.len());
    for pair_task in pair_tasks {
        let query_qc = &path_to_qc[&pair_task.canonical_query_path];
        let reference_qc = &path_to_qc[&pair_task.canonical_reference_path];
        let skani_hit = skani_hits_map.get(&(pair_task.query_hash, pair_task.reference_hash));
        if let Some(&prefilter_status) = prefiltered_pair_statuses.get(&pair_task.pair_identifier) {
            output_rows.push(build_prefiltered_row(
                &pair_task.pair_identifier,
                prefilter_status,
                query_qc,
                reference_qc,
                alignment_backend,
                skani_hit,
                qc_thresholds,
            ));
        } else {
            let (ref cached_record, cache_hit) = cached_results[&pair_task.pair_identifier];
            output_rows.push(build_output_row(
                query_qc,
                reference_qc,
                cached_record,
                cache_hit,
                0,
                skani_hit,
                qc_thresholds,
            ));
        }
    }
    let genomes_output: Vec<GenomeQualityControl> = path_to_qc.into_values().collect();
    Ok((genomes_output, output_rows, run_timings))
}

fn print_usage() {
    eprintln!(
        "dddh-core {} — Local GBDP Formula 2 (d4)-based dDDH Estimator\n\
        \nUSAGE:\n\
          dddh-core pair --fasta-a <A> --fasta-b <B> --out <tsv> [OPTIONS]\n\
          dddh-core query --query <A> --targets <dir|list> --out <tsv> [OPTIONS]\n\
          dddh-core all-vs-all --inputs <dir|list> [--include-self] --out <tsv> [--matrix-out <tsv>] [OPTIONS]\n\
          dddh-core batch --manifest-in <pairs.tsv> --out <tsv> [OPTIONS]\n\
          dddh-core parse-hsps --hsp-tsv-ab <tsv1> --hsp-tsv-ba <tsv2> --len-a <N> --len-b <M> [OPTIONS]\n\
        \nCOMMON OPTIONS:\n\
          --manifest <json>              Write run_manifest.json\n\
          --cache-dir <dir>              Cache root (default: 04_results/cache)\n\
          --hsp-cache-dir <dir>          Optional directional raw HSP cache dir keyed on alignment params only\n\
          --no-cache                     Disable persistent pair & BLASTDB caches\n\
          --jobs <N>                     Concurrent pair workers (default: 1)\n\
          --engine <blastn|nucmer>       Alignment backend engine (default: blastn)\n\
          --bootstrap <N>                GBDP trimmed-HSP bootstrap replicates (default: 0 = disabled)\n\
          --calibrate                    Append native GGDC 3.0 calibrated dDDH%%, Model C.I., and Prob(DDH >= 70%%) columns\n\
          --calibrate-json <path>        Use custom exported calibration JSON file (implies --calibrate)\n\
          --threads-per-blast <N>        Threads per alignment worker (default: 1)\n\
          --trim-mode <mode>             btop_exact (default) | btop_query_only | interval_proportional | interval_query_only | greedy_drop\n\
          --hsp-len-metric <metric>      mean_span (default) | query_span | aln_len\n\
          --min-hsp-len <bp>             Minimum surviving segment length (default: 1)\n\
          --min-mean-cov <float>         Mean coverage threshold below which OK pairs emit LOW_COVERAGE_D4_UNRELIABLE (default: 0.05)\n\
          --min-hsp-total-bp <N>         Optional trimmed HSP bp floor for LOW_COVERAGE_D4_UNRELIABLE (default: 0 = disabled)\n\
          --ani                          Run skani and append skani_ani, skani_af_query, skani_af_ref columns\n\
          --prefilter-ani <float>        Skip alignment below skani ANI cutoff (default: 0.0 = disabled)\n\
          --prefilter-af <float>         Skip alignment below min(skani_af_query, skani_af_ref) cutoff (default: 0.0 = disabled)\n\
          --skani-bin <path>             Explicit path to skani\n\
          --task <blastn>                BLAST task (default: blastn)\n\
          --evalue <val>                 BLAST evalue threshold (default: 10)\n\
          --word-size <N>                BLAST word size override\n\
          --dust <yes|no|params>         BLAST dust filter (default: no)\n\
          --soft-masking <true|false>    BLAST soft masking (default: false)\n\
          --max-target-seqs <N>          BLAST max_target_seqs (default: 100000)\n\
          --blast-arg <token>            Extra token forwarded to blastn (repeatable)\n\
          --blastn-bin <path>            Explicit path to blastn\n\
          --makeblastdb-bin <path>       Explicit path to makeblastdb\n\
          --nucmer-bin <path>            Explicit path to nucmer\n",
        env!("CARGO_PKG_VERSION")
    );
}

fn read_next_argument(
    cli_args: &[String],
    arg_index: &mut usize,
    flag_name: &str,
) -> Result<String, String> {
    if *arg_index + 1 >= cli_args.len() {
        return Err(format!("Missing value after {}", flag_name));
    }
    *arg_index += 1;
    Ok(cli_args[*arg_index].clone())
}

fn run_parse_hsps(subcommand_args: &[String]) -> Result<(), String> {
    let mut forward_hsp_path: Option<PathBuf> = None;
    let mut reverse_hsp_path: Option<PathBuf> = None;
    let mut first_genome_length: Option<u64> = None;
    let mut second_genome_length: Option<u64> = None;
    let mut trim_mode = TrimMode::BtopExact;
    let mut length_metric = HspLengthMetric::MeanSpan;
    let mut minimum_hsp_length = 1u64;

    let mut arg_index = 0;
    while arg_index < subcommand_args.len() {
        match subcommand_args[arg_index].as_str() {
            "--hsp-tsv-ab" => {
                forward_hsp_path = Some(PathBuf::from(read_next_argument(
                    subcommand_args,
                    &mut arg_index,
                    "--hsp-tsv-ab",
                )?))
            }
            "--hsp-tsv-ba" => {
                reverse_hsp_path = Some(PathBuf::from(read_next_argument(
                    subcommand_args,
                    &mut arg_index,
                    "--hsp-tsv-ba",
                )?))
            }
            "--len-a" => {
                first_genome_length = Some(
                    read_next_argument(subcommand_args, &mut arg_index, "--len-a")?
                        .parse()
                        .map_err(|parse_error| format!("Invalid --len-a: {}", parse_error))?,
                )
            }
            "--len-b" => {
                second_genome_length = Some(
                    read_next_argument(subcommand_args, &mut arg_index, "--len-b")?
                        .parse()
                        .map_err(|parse_error| format!("Invalid --len-b: {}", parse_error))?,
                )
            }
            "--trim-mode" => {
                trim_mode = TrimMode::from_str(&read_next_argument(
                    subcommand_args,
                    &mut arg_index,
                    "--trim-mode",
                )?)?
            }
            "--hsp-len-metric" => {
                length_metric = HspLengthMetric::from_str(&read_next_argument(
                    subcommand_args,
                    &mut arg_index,
                    "--hsp-len-metric",
                )?)?
            }
            "--min-hsp-len" => {
                minimum_hsp_length =
                    read_next_argument(subcommand_args, &mut arg_index, "--min-hsp-len")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --min-hsp-len: {}", parse_error)
                        })?
            }
            other_flag => return Err(format!("Unknown parse-hsps option: {}", other_flag)),
        }
        arg_index += 1;
    }

    let load_hsp_file = |hsp_file_path: &Path| -> Result<Vec<HspRecord>, String> {
        let file_text = fs::read_to_string(hsp_file_path).map_err(|io_error| {
            format!("Failed reading {}: {}", hsp_file_path.display(), io_error)
        })?;
        let mut parsed_records = Vec::new();
        for raw_line in file_text.lines() {
            if raw_line.trim().is_empty() || raw_line.starts_with('#') {
                continue;
            }
            parsed_records.push(HspRecord::parse_tabular_line(raw_line)?);
        }
        Ok(parsed_records)
    };

    let forward_hsps = load_hsp_file(&forward_hsp_path.ok_or("Missing --hsp-tsv-ab")?)?;
    let reverse_hsps = load_hsp_file(&reverse_hsp_path.ok_or("Missing --hsp-tsv-ba")?)?;
    let length_one = first_genome_length.ok_or("Missing --len-a")?;
    let length_two = second_genome_length.ok_or("Missing --len-b")?;

    let forward_stats =
        resolve_overlaps(&forward_hsps, trim_mode, length_metric, minimum_hsp_length)?;
    let reverse_stats =
        resolve_overlaps(&reverse_hsps, trim_mode, length_metric, minimum_hsp_length)?;
    let gbdp_metrics =
        compute_gbdp_distances(length_one, length_two, &forward_stats, &reverse_stats);

    println!("d0\td4\td6\th_total\ti_total\traw_hsps\ttrimmed_hsps\tcov_g1\tcov_g2");
    println!(
        "{:.8}\t{:.8}\t{:.8}\t{:.2}\t{:.2}\t{}\t{}\t{:.8}\t{:.8}",
        gbdp_metrics.distance_d0,
        gbdp_metrics.distance_d4,
        gbdp_metrics.distance_d6,
        gbdp_metrics.total_trimmed_length,
        gbdp_metrics.total_identical_bases,
        gbdp_metrics.raw_hsp_count,
        gbdp_metrics.trimmed_hsp_count,
        gbdp_metrics.first_genome_coverage,
        gbdp_metrics.second_genome_coverage
    );
    Ok(())
}

fn run_cli() -> Result<(), String> {
    let cli_args: Vec<String> = env::args().collect();
    if cli_args.len() < 2 || cli_args[1] == "--help" || cli_args[1] == "-h" {
        print_usage();
        return Ok(());
    }
    let subcommand = cli_args[1].as_str();
    let remaining_args = &cli_args[2..];

    if subcommand == "parse-hsps" {
        return run_parse_hsps(remaining_args);
    }

    let mut fasta_a_path: Option<PathBuf> = None;
    let mut fasta_b_path: Option<PathBuf> = None;
    let mut query_fasta_path: Option<PathBuf> = None;
    let mut targets_spec_path: Option<PathBuf> = None;
    let mut inputs_spec_path: Option<PathBuf> = None;
    let mut manifest_input_path: Option<PathBuf> = None;
    let mut include_self_pairs = false;
    let mut output_tsv_path: Option<PathBuf> = None;
    let mut matrix_output_path: Option<PathBuf> = None;
    let mut matrix_metric = "d4".to_string();
    let mut manifest_output_path: Option<PathBuf> = None;
    let mut cache_directory = PathBuf::from("04_results/cache");
    let mut hsp_cache_directory: Option<PathBuf> = None;
    let mut use_cache = true;
    let mut worker_jobs = 1usize;
    let mut engine_name = "blastn".to_string();
    let mut bootstrap_replicates = 0usize;
    let mut calibrate_enabled = false;
    let mut calibrate_json_path: Option<PathBuf> = None;

    let mut blastn_override: Option<String> = None;
    let mut makeblastdb_override: Option<String> = None;
    let mut nucmer_override: Option<String> = None;
    let mut task = "blastn".to_string();
    let mut expect_value = "10".to_string();
    let mut word_size: Option<u32> = None;
    let mut dust_filter = "no".to_string();
    let mut soft_masking = "false".to_string();
    let mut max_target_seqs = 100_000u64;
    let mut extra_blast_args: Vec<String> = Vec::new();
    let mut threads_per_blast = 1u32;
    let mut trim_mode = TrimMode::BtopExact;
    let mut length_metric = HspLengthMetric::MeanSpan;
    let mut minimum_hsp_length = 1u64;
    let mut minimum_mean_coverage = 0.05f64;
    let mut minimum_hsp_total_bp = 0u64;
    let mut ani_enabled = false;
    let mut prefilter_ani_cutoff = 0.0f64;
    let mut prefilter_af_cutoff = 0.0f64;
    let mut skani_override: Option<String> = None;

    let mut arg_index = 0;
    while arg_index < remaining_args.len() {
        match remaining_args[arg_index].as_str() {
            "--fasta-a" => {
                fasta_a_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--fasta-a",
                )?))
            }
            "--fasta-b" => {
                fasta_b_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--fasta-b",
                )?))
            }
            "--query" => {
                query_fasta_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--query",
                )?))
            }
            "--targets" => {
                targets_spec_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--targets",
                )?))
            }
            "--inputs" => {
                inputs_spec_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--inputs",
                )?))
            }
            "--manifest-in" => {
                manifest_input_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--manifest-in",
                )?))
            }
            "--include-self" => include_self_pairs = true,
            "--out" => {
                output_tsv_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--out",
                )?))
            }
            "--matrix-out" => {
                matrix_output_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--matrix-out",
                )?))
            }
            "--matrix-metric" => {
                matrix_metric =
                    read_next_argument(remaining_args, &mut arg_index, "--matrix-metric")?
            }
            "--manifest" => {
                manifest_output_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--manifest",
                )?))
            }
            "--cache-dir" => {
                cache_directory = PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--cache-dir",
                )?)
            }
            "--hsp-cache-dir" => {
                hsp_cache_directory = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--hsp-cache-dir",
                )?))
            }
            "--no-cache" => use_cache = false,
            "--jobs" => {
                worker_jobs = read_next_argument(remaining_args, &mut arg_index, "--jobs")?
                    .parse()
                    .map_err(|parse_error| format!("Invalid --jobs: {}", parse_error))?;
                if worker_jobs == 0 {
                    return Err("--jobs must be >= 1".to_string());
                }
            }
            "--threads-per-blast" => {
                threads_per_blast =
                    read_next_argument(remaining_args, &mut arg_index, "--threads-per-blast")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --threads-per-blast: {}", parse_error)
                        })?;
                if threads_per_blast == 0 {
                    return Err("--threads-per-blast must be >= 1".to_string());
                }
            }
            "--trim-mode" => {
                trim_mode = TrimMode::from_str(&read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--trim-mode",
                )?)?
            }
            "--hsp-len-metric" => {
                length_metric = HspLengthMetric::from_str(&read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--hsp-len-metric",
                )?)?
            }
            "--min-hsp-len" => {
                minimum_hsp_length =
                    read_next_argument(remaining_args, &mut arg_index, "--min-hsp-len")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --min-hsp-len: {}", parse_error)
                        })?
            }
            "--task" => task = read_next_argument(remaining_args, &mut arg_index, "--task")?,
            "--evalue" => {
                expect_value = read_next_argument(remaining_args, &mut arg_index, "--evalue")?
            }
            "--word-size" => {
                word_size = Some(
                    read_next_argument(remaining_args, &mut arg_index, "--word-size")?
                        .parse()
                        .map_err(|parse_error| format!("Invalid --word-size: {}", parse_error))?,
                )
            }
            "--dust" => dust_filter = read_next_argument(remaining_args, &mut arg_index, "--dust")?,
            "--soft-masking" => {
                soft_masking =
                    read_next_argument(remaining_args, &mut arg_index, "--soft-masking")?
            }
            "--max-target-seqs" => {
                max_target_seqs =
                    read_next_argument(remaining_args, &mut arg_index, "--max-target-seqs")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --max-target-seqs: {}", parse_error)
                        })?
            }
            "--blast-arg" => {
                extra_blast_args.push(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--blast-arg",
                )?);
            }
            "--blastn-bin" => {
                blastn_override = Some(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--blastn-bin",
                )?)
            }
            "--makeblastdb-bin" => {
                makeblastdb_override = Some(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--makeblastdb-bin",
                )?)
            }
            "--nucmer-bin" => {
                nucmer_override = Some(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--nucmer-bin",
                )?)
            }
            "--engine" => {
                engine_name = read_next_argument(remaining_args, &mut arg_index, "--engine")?
                    .to_ascii_lowercase();
                if engine_name != "blastn" && engine_name != "nucmer" {
                    return Err(format!(
                        "Invalid --engine '{}'; expected blastn | nucmer",
                        engine_name
                    ));
                }
            }
            "--bootstrap" => {
                bootstrap_replicates =
                    read_next_argument(remaining_args, &mut arg_index, "--bootstrap")?
                        .parse()
                        .map_err(|parse_error| format!("Invalid --bootstrap: {}", parse_error))?;
            }
            "--calibrate" => calibrate_enabled = true,
            "--calibrate-json" => {
                calibrate_enabled = true;
                calibrate_json_path = Some(PathBuf::from(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--calibrate-json",
                )?));
            }
            "--ani" => ani_enabled = true,
            "--prefilter-ani" => {
                prefilter_ani_cutoff =
                    read_next_argument(remaining_args, &mut arg_index, "--prefilter-ani")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --prefilter-ani: {}", parse_error)
                        })?;
                if !(0.0..=100.0).contains(&prefilter_ani_cutoff) {
                    return Err("--prefilter-ani must be in [0.0, 100.0]".to_string());
                }
            }
            "--prefilter-af" => {
                prefilter_af_cutoff =
                    read_next_argument(remaining_args, &mut arg_index, "--prefilter-af")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --prefilter-af: {}", parse_error)
                        })?;
                if !(0.0..=100.0).contains(&prefilter_af_cutoff) {
                    return Err("--prefilter-af must be in [0.0, 100.0]".to_string());
                }
            }
            "--min-mean-cov" => {
                minimum_mean_coverage =
                    read_next_argument(remaining_args, &mut arg_index, "--min-mean-cov")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --min-mean-cov: {}", parse_error)
                        })?;
                if !(0.0..=1.0).contains(&minimum_mean_coverage) {
                    return Err("--min-mean-cov must be in [0.0, 1.0]".to_string());
                }
            }
            "--min-hsp-total-bp" => {
                minimum_hsp_total_bp =
                    read_next_argument(remaining_args, &mut arg_index, "--min-hsp-total-bp")?
                        .parse()
                        .map_err(|parse_error| {
                            format!("Invalid --min-hsp-total-bp: {}", parse_error)
                        })?;
            }
            "--skani-bin" => {
                skani_override = Some(read_next_argument(
                    remaining_args,
                    &mut arg_index,
                    "--skani-bin",
                )?)
            }
            "--help" | "-h" => {
                print_usage();
                return Ok(());
            }
            other_flag => return Err(format!("Unknown argument '{}'", other_flag)),
        }
        arg_index += 1;
    }

    let calibration_model = if calibrate_enabled {
        let loaded_model = match &calibrate_json_path {
            Some(custom_json_path) => calibration::CalibrationModel::load_from_json_path(custom_json_path)?,
            None => calibration::CalibrationModel::load_embedded()?,
        };
        Some(loaded_model)
    } else {
        None
    };

    let resolved_output_tsv = output_tsv_path.ok_or("Missing required --out <tsv>")?;
    let (alignment_backend, blastn_version, makeblastdb_version, nucmer_version) =
        if engine_name == "nucmer" {
            let nucmer_binary =
                resolve_tool_binary(nucmer_override.as_deref(), "NUCMER_BIN", "nucmer")?;
            let detected_nucmer_version = query_nucmer_version(&nucmer_binary);
            let mummer_config = MummerConfig {
                nucmer_binary,
                threads_per_worker: threads_per_blast,
                trim_mode,
                length_metric,
                minimum_hsp_length,
            };
            (
                AlignmentBackend::Nucmer(mummer_config),
                None,
                None,
                Some(detected_nucmer_version),
            )
        } else {
            let blastn_binary =
                resolve_tool_binary(blastn_override.as_deref(), "BLASTN_BIN", "blastn")?;
            let makeblastdb_binary = resolve_tool_binary(
                makeblastdb_override.as_deref(),
                "MAKEBLASTDB_BIN",
                "makeblastdb",
            )?;
            let detected_blastn_version = query_binary_version(&blastn_binary);
            let detected_makeblastdb_version = query_binary_version(&makeblastdb_binary);
            let blast_config = BlastConfig {
                blastn_binary,
                makeblastdb_binary,
                task,
                expect_value,
                word_size,
                dust_filter,
                soft_masking,
                max_target_seqs,
                threads_per_blast,
                extra_args: extra_blast_args,
                trim_mode,
                length_metric,
                minimum_hsp_length,
                hsp_cache_dir: hsp_cache_directory,
            };
            (
                AlignmentBackend::Blast(blast_config),
                Some(detected_blastn_version),
                Some(detected_makeblastdb_version),
                None,
            )
        };

    let skani_active = ani_enabled || prefilter_ani_cutoff > 0.0 || prefilter_af_cutoff > 0.0;
    let (skani_binary, skani_version) = if skani_active {
        let resolved_skani =
            resolve_tool_binary(skani_override.as_deref(), "SKANI_BIN", "skani")?;
        let version_string = query_skani_version(&resolved_skani);
        (Some(resolved_skani), Some(version_string))
    } else {
        (None, None)
    };
    let include_skani_columns = skani_active;
    let skani_config = SkaniConfig {
        enabled: ani_enabled,
        prefilter_ani_cutoff,
        prefilter_af_cutoff,
        skani_binary,
    };
    let qc_thresholds = QualityControlThresholds {
        minimum_mean_coverage,
        minimum_hsp_total_bp,
    };

    let pair_specs: Vec<(PathBuf, PathBuf)> = match subcommand {
        "pair" => {
            let query_path = fasta_a_path.ok_or("pair mode requires --fasta-a")?;
            let reference_path = fasta_b_path.ok_or("pair mode requires --fasta-b")?;
            vec![(query_path, reference_path)]
        }
        "query" => {
            let query_path = query_fasta_path.ok_or("query mode requires --query")?;
            let target_fastas =
                resolve_input_list(&targets_spec_path.ok_or("query mode requires --targets")?)?;
            target_fastas
                .into_iter()
                .map(|target_path| (query_path.clone(), target_path))
                .collect()
        }
        "all-vs-all" => {
            let input_fastas =
                resolve_input_list(&inputs_spec_path.ok_or("all-vs-all mode requires --inputs")?)?;
            let mut triangle_pairs = Vec::new();
            for outer_index in 0..input_fastas.len() {
                let inner_start = if include_self_pairs {
                    outer_index
                } else {
                    outer_index + 1
                };
                for inner_index in inner_start..input_fastas.len() {
                    triangle_pairs.push((
                        input_fastas[outer_index].clone(),
                        input_fastas[inner_index].clone(),
                    ));
                }
            }
            if triangle_pairs.is_empty() {
                return Err(
                    "all-vs-all requires at least 2 genomes (or --include-self)".to_string(),
                );
            }
            triangle_pairs
        }
        "batch" => read_batch_manifest(
            &manifest_input_path.ok_or("batch mode requires --manifest-in")?,
        )?,
        unknown_subcommand => {
            print_usage();
            return Err(format!("Unknown subcommand '{}'", unknown_subcommand));
        }
    };

    let pipeline_timer = Instant::now();
    let (genome_list, pair_rows, mut run_timings) = evaluate_pairs(
        &pair_specs,
        &cache_directory,
        use_cache,
        worker_jobs,
        bootstrap_replicates,
        &alignment_backend,
        &skani_config,
        &qc_thresholds,
    )?;
    run_timings.total_elapsed_milliseconds = pipeline_timer.elapsed().as_millis();

    write_tsv_results(
        &resolved_output_tsv,
        &pair_rows,
        include_skani_columns,
        bootstrap_replicates > 0,
        calibration_model.as_ref(),
    )?;
    if let Some(matrix_path) = matrix_output_path {
        write_symmetric_matrix(&matrix_path, &genome_list, &pair_rows, &matrix_metric)?;
    }
    if let Some(manifest_path) = manifest_output_path {
        write_run_manifest(
            &manifest_path,
            subcommand,
            &resolved_output_tsv,
            &cache_directory,
            use_cache,
            worker_jobs,
            blastn_version.as_deref(),
            makeblastdb_version.as_deref(),
            nucmer_version.as_deref(),
            skani_version.as_deref(),
            ani_enabled,
            prefilter_ani_cutoff,
            prefilter_af_cutoff,
            bootstrap_replicates,
            calibration_model
                .as_ref()
                .map(|model_ref| model_ref.calibration_status.as_str()),
            &qc_thresholds,
            alignment_backend.as_manifest_config(),
            &genome_list,
            &pair_rows,
            &run_timings,
        )?;
    }

    Ok(())
}

fn main() {
    if let Err(cli_error) = run_cli() {
        eprintln!("ERROR: {}", cli_error);
        process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sort_task_queue_lpt_ordering_and_tiebreakers() {
        let mut genome_lengths: BTreeMap<String, u64> = BTreeMap::new();
        genome_lengths.insert("g_9m".to_string(), 9_000_000);
        genome_lengths.insert("g_8m".to_string(), 8_000_000);
        genome_lengths.insert("g_6m".to_string(), 6_000_000);
        genome_lengths.insert("g_4m".to_string(), 4_000_000);
        genome_lengths.insert("g_3m".to_string(), 3_000_000);
        genome_lengths.insert("g_5m".to_string(), 5_000_000);
        genome_lengths.insert("g_2m".to_string(), 2_000_000);

        let mut task_queue = vec![
            (
                "pair_small".to_string(),
                "g_5m".to_string(),
                "g_2m".to_string(),
            ), // sum=7M, max=5M
            (
                "pair_balanced".to_string(),
                "g_6m".to_string(),
                "g_6m".to_string(),
            ), // sum=12M, max=6M
            (
                "pair_gamma".to_string(),
                "g_4m".to_string(),
                "g_8m".to_string(),
            ), // sum=12M, max=8M
            (
                "pair_skewed".to_string(),
                "g_3m".to_string(),
                "g_9m".to_string(),
            ), // sum=12M, max=9M
            (
                "pair_alpha".to_string(),
                "g_8m".to_string(),
                "g_4m".to_string(),
            ), // sum=12M, max=8M
            (
                "pair_beta".to_string(),
                "g_4m".to_string(),
                "g_8m".to_string(),
            ), // sum=12M, max=8M
            (
                "pair_largest".to_string(),
                "g_8m".to_string(),
                "g_9m".to_string(),
            ), // sum=17M, max=9M
        ];

        sort_task_queue_lpt(&mut task_queue, |genome_hash| {
            *genome_lengths.get(genome_hash).unwrap_or(&0)
        });

        let ordered_ids: Vec<&str> = task_queue
            .iter()
            .map(|task_entry| task_entry.0.as_str())
            .collect();
        assert_eq!(
            ordered_ids,
            vec![
                "pair_largest",
                "pair_skewed",
                "pair_alpha",
                "pair_beta",
                "pair_gamma",
                "pair_balanced",
                "pair_small",
            ]
        );
    }
}
