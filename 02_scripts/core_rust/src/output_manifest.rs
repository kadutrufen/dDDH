//! TSV result serialization, symmetric matrix writer, and JSON run manifest writer.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::blast_aligner::BlastConfig;
use crate::calibration::CalibrationModel;
use crate::fasta_parser::GenomeQualityControl;
use crate::hsp_trimming::BootstrapMetrics;
use crate::mummer_aligner::MummerConfig;

#[derive(Clone, Copy, Debug)]
pub struct QualityControlThresholds {
    pub minimum_mean_coverage: f64,
    pub minimum_hsp_total_bp: u64,
}

impl Default for QualityControlThresholds {
    fn default() -> Self {
        Self {
            minimum_mean_coverage: 0.05,
            minimum_hsp_total_bp: 0,
        }
    }
}

/// Evaluate biological/alignment QC warning flags without mutating raw GBDP distances.
/// Emits sorted semicolon-delimited flags or `"NONE"` when no flag triggers.
pub fn evaluate_qc_flags(
    status: &str,
    len_query: u64,
    len_ref: u64,
    delta_gc: f64,
    mean_coverage: Option<f64>,
    hsp_length_sum: Option<f64>,
    skani_ani: Option<f64>,
    skani_af_query: Option<f64>,
    skani_af_ref: Option<f64>,
    thresholds: &QualityControlThresholds,
) -> String {
    let mut active_flags: Vec<&'static str> = Vec::new();

    if status == "OK" {
        let low_mean_coverage = mean_coverage.unwrap_or(0.0) < thresholds.minimum_mean_coverage;
        let low_hsp_total = thresholds.minimum_hsp_total_bp > 0
            && hsp_length_sum.unwrap_or(0.0) < (thresholds.minimum_hsp_total_bp as f64);
        if low_mean_coverage || low_hsp_total {
            active_flags.push("LOW_COVERAGE_D4_UNRELIABLE");
        }
    }

    if let (Some(ani_value), Some(af_query_value), Some(af_ref_value)) =
        (skani_ani, skani_af_query, skani_af_ref)
    {
        if ani_value >= 95.0 && af_query_value.min(af_ref_value) < 10.0 {
            active_flags.push("SKANI_HIGH_ANI_LOW_AF");
        }
    }

    if delta_gc > 1.0 {
        active_flags.push("DELTA_GC_GT_1PCT");
    }

    let min_genome_length = len_query.min(len_ref).max(1) as f64;
    let max_genome_length = len_query.max(len_ref) as f64;
    if (max_genome_length / min_genome_length) > 2.0 {
        active_flags.push("SIZE_ASYMMETRY_GT_2X");
    }

    if active_flags.is_empty() {
        return "NONE".to_string();
    }
    active_flags.sort_unstable();
    active_flags.dedup();
    active_flags.join(";")
}

#[derive(Clone, Debug)]
pub struct PairOutputRow {
    pub pair_identifier: String,
    pub query_label: String,
    pub ref_label: String,
    pub hash_query: String,
    pub hash_ref: String,
    pub len_query: u64,
    pub len_ref: u64,
    pub contigs_query: usize,
    pub contigs_ref: usize,
    pub gc_query: f64,
    pub gc_ref: f64,
    pub delta_gc: f64,
    pub distance_d0: Option<f64>,
    pub distance_d4: Option<f64>,
    pub distance_d6: Option<f64>,
    pub raw_hsp_count: Option<usize>,
    pub trimmed_hsp_count: Option<usize>,
    pub hsp_length_sum: Option<f64>,
    pub identity_sum: Option<f64>,
    pub coverage_query: Option<f64>,
    pub coverage_ref: Option<f64>,
    pub mean_coverage: Option<f64>,
    pub hsp_identity_percentage: Option<f64>,
    pub alignment_engine: String,
    pub trim_mode: String,
    pub parameter_hash: String,
    pub cache_hit: bool,
    pub status: String,
    pub qc_flags: String,
    pub elapsed_milliseconds: u128,
    pub skani_ani: Option<f64>,
    pub skani_af_query: Option<f64>,
    pub skani_af_ref: Option<f64>,
    pub bootstrap_metrics: Option<BootstrapMetrics>,
}

#[derive(Clone, Debug, Default)]
pub struct RunTimings {
    pub total_elapsed_milliseconds: u128,
    pub fasta_qc_milliseconds: u128,
    pub skani_milliseconds: u128,
    pub makedb_milliseconds: u128,
    pub blastn_stream_milliseconds: u128,
    pub hsp_trim_milliseconds: u128,
    pub bootstrap_milliseconds: u128,
}

#[derive(Clone, Copy, Debug)]
pub enum ManifestEngineConfig<'config> {
    Blast(&'config BlastConfig),
    Nucmer(&'config MummerConfig),
}

pub fn escape_json_string(raw_text: &str) -> String {
    let mut escaped = String::with_capacity(raw_text.len() + 4);
    for character in raw_text.chars() {
        match character {
            '"' => escaped.push_str("\\\""),
            '\\' => escaped.push_str("\\\\"),
            '\n' => escaped.push_str("\\n"),
            '\r' => escaped.push_str("\\r"),
            '\t' => escaped.push_str("\\t"),
            control_char if (control_char as u32) < 0x20 => {
                escaped.push_str(&format!("\\u{:04x}", control_char as u32))
            }
            normal_char => escaped.push(normal_char),
        }
    }
    escaped
}

fn format_optional_float(optional_value: Option<f64>, precision: usize) -> String {
    match optional_value {
        Some(numeric_value) => format!("{:.1$}", numeric_value, precision),
        None => "NA".to_string(),
    }
}

fn format_optional_usize(optional_value: Option<usize>) -> String {
    match optional_value {
        Some(integer_value) => integer_value.to_string(),
        None => "NA".to_string(),
    }
}

fn format_optional_bool(optional_flag: Option<bool>) -> &'static str {
    match optional_flag {
        Some(true) => "TRUE",
        Some(false) => "FALSE",
        None => "NA",
    }
}

fn format_required_bool(flag_value: bool) -> &'static str {
    if flag_value {
        "TRUE"
    } else {
        "FALSE"
    }
}

pub fn write_tsv_results(
    output_path: &Path,
    pair_rows: &[PairOutputRow],
    include_skani_columns: bool,
    include_bootstrap_columns: bool,
    calibration_model: Option<&CalibrationModel>,
) -> Result<(), String> {
    if let Some(parent_directory) = output_path.parent() {
        if !parent_directory.as_os_str().is_empty() {
            fs::create_dir_all(parent_directory).map_err(|io_error| {
                format!(
                    "Failed creating output dir {}: {}",
                    parent_directory.display(),
                    io_error
                )
            })?;
        }
    }
    let output_file = File::create(output_path).map_err(|io_error| {
        format!("Failed creating TSV {}: {}", output_path.display(), io_error)
    })?;
    let mut buffered_writer = BufWriter::new(output_file);

    write!(
        buffered_writer,
        "pair_id\tquery_label\tref_label\thash_query\thash_ref\tlen_query\tlen_ref\tcontigs_query\tcontigs_ref\tgc_query\tgc_ref\tdelta_gc\td0\td4\td6\thsp_count_raw\thsp_count_trimmed\thsp_len_sum\tident_sum\tcov_query\tcov_ref\tmean_cov\thsp_ident_pct\tengine\ttrim_mode\tparam_hash\tcache_hit\tstatus\tqc_flags\telapsed_ms"
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    if include_skani_columns {
        write!(buffered_writer, "\tskani_ani\tskani_af_query\tskani_af_ref")
            .map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    if include_bootstrap_columns {
        write!(
            buffered_writer,
            "\td0_boot_low\td0_boot_high\td4_boot_low\td4_boot_high\td4_boot_sd\td6_boot_low\td6_boot_high"
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    if calibration_model.is_some() {
        write!(
            buffered_writer,
            "\tdddh_f1_pct\tdddh_f1_ci_low\tdddh_f1_ci_high\tprob_dddh_ge_70_f1\tdddh_f2_pct\tdddh_f2_ci_low\tdddh_f2_ci_high\tprob_dddh_ge_70_f2\tdddh_f3_pct\tdddh_f3_ci_low\tdddh_f3_ci_high\tprob_dddh_ge_70_f3\tspecies_same_70\tsubspecies_same_79\tborderline_70_flag\tdelta_gc_gt1pct_flag\tlow_cov_d4_unreliable_flag\tskani_high_ani_low_af_flag\tcalibration_status"
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    writeln!(buffered_writer).map_err(|io_error| format!("Write error: {}", io_error))?;

    for pair_row in pair_rows {
        write!(
            buffered_writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            pair_row.pair_identifier,
            pair_row.query_label,
            pair_row.ref_label,
            pair_row.hash_query,
            pair_row.hash_ref,
            pair_row.len_query,
            pair_row.len_ref,
            pair_row.contigs_query,
            pair_row.contigs_ref,
            pair_row.gc_query,
            pair_row.gc_ref,
            pair_row.delta_gc,
            format_optional_float(pair_row.distance_d0, 8),
            format_optional_float(pair_row.distance_d4, 8),
            format_optional_float(pair_row.distance_d6, 8),
            format_optional_usize(pair_row.raw_hsp_count),
            format_optional_usize(pair_row.trimmed_hsp_count),
            format_optional_float(pair_row.hsp_length_sum, 2),
            format_optional_float(pair_row.identity_sum, 2),
            format_optional_float(pair_row.coverage_query, 8),
            format_optional_float(pair_row.coverage_ref, 8),
            format_optional_float(pair_row.mean_coverage, 8),
            format_optional_float(pair_row.hsp_identity_percentage, 6),
            pair_row.alignment_engine,
            pair_row.trim_mode,
            pair_row.parameter_hash,
            pair_row.cache_hit,
            pair_row.status,
            pair_row.qc_flags,
            pair_row.elapsed_milliseconds,
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        if include_skani_columns {
            write!(
                buffered_writer,
                "\t{}\t{}\t{}",
                format_optional_float(pair_row.skani_ani, 4),
                format_optional_float(pair_row.skani_af_query, 4),
                format_optional_float(pair_row.skani_af_ref, 4),
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        }
        if include_bootstrap_columns {
            if let Some(boot_vals) = pair_row.bootstrap_metrics {
                write!(
                    buffered_writer,
                    "\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.8}",
                    boot_vals.d0_boot_low,
                    boot_vals.d0_boot_high,
                    boot_vals.d4_boot_low,
                    boot_vals.d4_boot_high,
                    boot_vals.d4_boot_sd,
                    boot_vals.d6_boot_low,
                    boot_vals.d6_boot_high,
                )
                .map_err(|io_error| format!("Write error: {}", io_error))?;
            } else {
                write!(buffered_writer, "\tNA\tNA\tNA\tNA\tNA\tNA\tNA")
                    .map_err(|io_error| format!("Write error: {}", io_error))?;
            }
        }
        if let Some(active_calibration) = calibration_model {
            let calibrated_row = active_calibration.calibrate_pair_row(
                &pair_row.status,
                pair_row.distance_d0,
                pair_row.distance_d4,
                pair_row.distance_d6,
                pair_row.delta_gc,
                &pair_row.qc_flags,
            );
            write!(
                buffered_writer,
                "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                format_optional_float(calibrated_row.dddh_f1_pct, 4),
                format_optional_float(calibrated_row.dddh_f1_ci_low, 4),
                format_optional_float(calibrated_row.dddh_f1_ci_high, 4),
                format_optional_float(calibrated_row.prob_dddh_ge_70_f1, 4),
                format_optional_float(calibrated_row.dddh_f2_pct, 4),
                format_optional_float(calibrated_row.dddh_f2_ci_low, 4),
                format_optional_float(calibrated_row.dddh_f2_ci_high, 4),
                format_optional_float(calibrated_row.prob_dddh_ge_70_f2, 4),
                format_optional_float(calibrated_row.dddh_f3_pct, 4),
                format_optional_float(calibrated_row.dddh_f3_ci_low, 4),
                format_optional_float(calibrated_row.dddh_f3_ci_high, 4),
                format_optional_float(calibrated_row.prob_dddh_ge_70_f3, 4),
                format_optional_bool(calibrated_row.species_same_70),
                format_optional_bool(calibrated_row.subspecies_same_79),
                format_optional_bool(calibrated_row.borderline_70_flag),
                format_required_bool(calibrated_row.delta_gc_gt1pct_flag),
                format_required_bool(calibrated_row.low_cov_d4_unreliable_flag),
                format_required_bool(calibrated_row.skani_high_ani_low_af_flag),
                calibrated_row.calibration_status,
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        }
        writeln!(buffered_writer).map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    buffered_writer
        .flush()
        .map_err(|io_error| format!("Flush error: {}", io_error))?;
    Ok(())
}

pub fn write_symmetric_matrix(
    output_path: &Path,
    genome_list: &[GenomeQualityControl],
    pair_rows: &[PairOutputRow],
    distance_metric: &str,
) -> Result<(), String> {
    if let Some(parent_directory) = output_path.parent() {
        if !parent_directory.as_os_str().is_empty() {
            fs::create_dir_all(parent_directory).map_err(|io_error| {
                format!(
                    "Failed creating matrix dir {}: {}",
                    parent_directory.display(),
                    io_error
                )
            })?;
        }
    }
    let mut distance_lookup: BTreeMap<(String, String), f64> = BTreeMap::new();
    for pair_row in pair_rows {
        let distance_value = match distance_metric {
            "d0" => pair_row.distance_d0.unwrap_or(f64::NAN),
            "d6" => pair_row.distance_d6.unwrap_or(f64::NAN),
            _ => pair_row.distance_d4.unwrap_or(f64::NAN),
        };
        distance_lookup.insert(
            (pair_row.hash_query.clone(), pair_row.hash_ref.clone()),
            distance_value,
        );
        distance_lookup.insert(
            (pair_row.hash_ref.clone(), pair_row.hash_query.clone()),
            distance_value,
        );
    }

    let output_file = File::create(output_path).map_err(|io_error| {
        format!(
            "Failed creating matrix TSV {}: {}",
            output_path.display(),
            io_error
        )
    })?;
    let mut buffered_writer = BufWriter::new(output_file);

    write!(buffered_writer, "genome").map_err(|io_error| format!("Write error: {}", io_error))?;
    for genome_qc in genome_list {
        write!(buffered_writer, "\t{}", genome_qc.label)
            .map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    writeln!(buffered_writer).map_err(|io_error| format!("Write error: {}", io_error))?;

    for row_genome in genome_list {
        write!(buffered_writer, "{}", row_genome.label)
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        for column_genome in genome_list {
            let cell_value = if row_genome.genome_sha256 == column_genome.genome_sha256 {
                distance_lookup
                    .get(&(
                        row_genome.genome_sha256.clone(),
                        column_genome.genome_sha256.clone(),
                    ))
                    .copied()
                    .unwrap_or(0.0)
            } else {
                distance_lookup
                    .get(&(
                        row_genome.genome_sha256.clone(),
                        column_genome.genome_sha256.clone(),
                    ))
                    .copied()
                    .unwrap_or(f64::NAN)
            };
            if cell_value.is_nan() {
                write!(buffered_writer, "\tNA")
                    .map_err(|io_error| format!("Write error: {}", io_error))?;
            } else {
                write!(buffered_writer, "\t{:.8}", cell_value)
                    .map_err(|io_error| format!("Write error: {}", io_error))?;
            }
        }
        writeln!(buffered_writer).map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    buffered_writer
        .flush()
        .map_err(|io_error| format!("Flush error: {}", io_error))?;
    Ok(())
}

fn write_counts_json_object(
    buffered_writer: &mut BufWriter<File>,
    counts_map: &BTreeMap<String, usize>,
    indent_spaces: usize,
    trailing_comma: &str,
) -> Result<(), String> {
    let indent_text = " ".repeat(indent_spaces);
    if counts_map.is_empty() {
        writeln!(buffered_writer, "{{}}{}", trailing_comma)
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        return Ok(());
    }
    writeln!(buffered_writer, "{{").map_err(|io_error| format!("Write error: {}", io_error))?;
    let total_entries = counts_map.len();
    for (entry_index, (entry_key, entry_count)) in counts_map.iter().enumerate() {
        let entry_comma = if entry_index + 1 < total_entries { "," } else { "" };
        writeln!(
            buffered_writer,
            "{}  \"{}\": {}{}",
            indent_text,
            escape_json_string(entry_key),
            entry_count,
            entry_comma
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    writeln!(buffered_writer, "{}}}{}", indent_text, trailing_comma)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    Ok(())
}

pub fn write_run_manifest(
    output_path: &Path,
    execution_mode: &str,
    output_tsv_path: &Path,
    cache_directory: &Path,
    use_cache: bool,
    worker_jobs: usize,
    blastn_version: Option<&str>,
    makeblastdb_version: Option<&str>,
    nucmer_version: Option<&str>,
    skani_version: Option<&str>,
    ani_enabled: bool,
    prefilter_ani_cutoff: f64,
    prefilter_af_cutoff: f64,
    bootstrap_replicates: usize,
    calibration_status_opt: Option<&str>,
    qc_thresholds: &QualityControlThresholds,
    engine_config: ManifestEngineConfig<'_>,
    genome_list: &[GenomeQualityControl],
    pair_rows: &[PairOutputRow],
    run_timings: &RunTimings,
) -> Result<(), String> {
    if let Some(parent_directory) = output_path.parent() {
        if !parent_directory.as_os_str().is_empty() {
            fs::create_dir_all(parent_directory).map_err(|io_error| {
                format!(
                    "Failed creating manifest dir {}: {}",
                    parent_directory.display(),
                    io_error
                )
            })?;
        }
    }

    let cache_hits_count = pair_rows.iter().filter(|pair_row| pair_row.cache_hit).count();
    let prefiltered_count = pair_rows
        .iter()
        .filter(|pair_row| pair_row.status.starts_with("PREFILTERED_"))
        .count();
    let mut status_counts: BTreeMap<String, usize> = BTreeMap::new();
    let mut qc_flag_counts: BTreeMap<String, usize> = BTreeMap::new();
    for pair_row in pair_rows {
        *status_counts.entry(pair_row.status.clone()).or_insert(0) += 1;
        for flag_token in pair_row.qc_flags.split(';') {
            let trimmed_flag = flag_token.trim();
            if !trimmed_flag.is_empty() {
                *qc_flag_counts.entry(trimmed_flag.to_string()).or_insert(0) += 1;
            }
        }
    }
    let output_file = File::create(output_path).map_err(|io_error| {
        format!(
            "Failed creating manifest {}: {}",
            output_path.display(),
            io_error
        )
    })?;
    let mut buffered_writer = BufWriter::new(output_file);

    writeln!(buffered_writer, "{{").map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  \"tool\": \"dddh-core\",")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"tool_version\": \"{}\",",
        env!("CARGO_PKG_VERSION")
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"framing\": \"GBDP Formula 2 (d4)-based local dDDH estimator\","
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"mode\": \"{}\",",
        escape_json_string(execution_mode)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"output_tsv\": \"{}\",",
        escape_json_string(&output_tsv_path.to_string_lossy())
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"cache_dir\": \"{}\",",
        escape_json_string(&cache_directory.to_string_lossy())
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  \"cache_enabled\": {},", use_cache)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    let (engine_name, threads_per_worker, parameter_hash, trim_mode_str, len_metric_str, min_hsp_len) =
        match engine_config {
            ManifestEngineConfig::Blast(blast_config) => (
                "blastn",
                blast_config.threads_per_blast,
                blast_config.compute_parameter_hash(),
                blast_config.trim_mode.as_str(),
                blast_config.length_metric.as_str(),
                blast_config.minimum_hsp_length,
            ),
            ManifestEngineConfig::Nucmer(mummer_config) => (
                "nucmer",
                mummer_config.threads_per_worker,
                mummer_config.compute_parameter_hash(),
                mummer_config.resolve_effective_trim_mode().as_str(),
                mummer_config.length_metric.as_str(),
                mummer_config.minimum_hsp_length,
            ),
        };
    let format_nullable_string = |optional_text: Option<&str>| -> String {
        optional_text
            .map(|text_val| format!("\"{}\"", escape_json_string(text_val)))
            .unwrap_or_else(|| "null".to_string())
    };

    writeln!(
        buffered_writer,
        "  \"engine\": \"{}\",",
        escape_json_string(engine_name)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"blastn_version\": {},",
        format_nullable_string(blastn_version)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"makeblastdb_version\": {},",
        format_nullable_string(makeblastdb_version)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"nucmer_version\": {},",
        format_nullable_string(nucmer_version)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"skani_version\": {},",
        format_nullable_string(skani_version)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  \"parallelism\": {{")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "    \"workers\": {},", worker_jobs)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"threads_per_blast\": {},",
        threads_per_worker
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"total_threads_budget\": {}",
        worker_jobs * (threads_per_worker as usize)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  }},").map_err(|io_error| format!("Write error: {}", io_error))?;

    writeln!(buffered_writer, "  \"parameters\": {{")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"engine\": \"{}\",",
        escape_json_string(engine_name)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"param_hash\": \"{}\",",
        parameter_hash
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    match engine_config {
        ManifestEngineConfig::Blast(blast_config) => {
            writeln!(
                buffered_writer,
                "    \"task\": \"{}\",",
                escape_json_string(&blast_config.task)
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
            writeln!(
                buffered_writer,
                "    \"evalue\": \"{}\",",
                escape_json_string(&blast_config.expect_value)
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
            writeln!(
                buffered_writer,
                "    \"word_size\": {},",
                blast_config
                    .word_size
                    .map(|word_len| word_len.to_string())
                    .unwrap_or_else(|| "null".to_string())
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
            writeln!(
                buffered_writer,
                "    \"dust\": \"{}\",",
                escape_json_string(&blast_config.dust_filter)
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
            writeln!(
                buffered_writer,
                "    \"soft_masking\": \"{}\",",
                escape_json_string(&blast_config.soft_masking)
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
            writeln!(
                buffered_writer,
                "    \"max_target_seqs\": {},",
                blast_config.max_target_seqs
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        }
        ManifestEngineConfig::Nucmer(_mummer_config) => {
            writeln!(buffered_writer, "    \"nucmer_mode\": \"maxmatch\",")
                .map_err(|io_error| format!("Write error: {}", io_error))?;
        }
    }
    writeln!(
        buffered_writer,
        "    \"trim_mode\": \"{}\",",
        trim_mode_str
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"hsp_len_metric\": \"{}\",",
        len_metric_str
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"min_hsp_len\": {},",
        min_hsp_len
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"bootstrap_replicates\": {},",
        bootstrap_replicates
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"calibrated\": {},",
        calibration_status_opt.is_some()
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"calibration_status\": {},",
        format_nullable_string(calibration_status_opt)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "    \"ani_enabled\": {},", ani_enabled)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"prefilter_ani\": {:.4},",
        prefilter_ani_cutoff
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"prefilter_af\": {:.4},",
        prefilter_af_cutoff
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"min_mean_cov\": {:.6},",
        qc_thresholds.minimum_mean_coverage
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"min_hsp_total_bp\": {}",
        qc_thresholds.minimum_hsp_total_bp
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  }},").map_err(|io_error| format!("Write error: {}", io_error))?;

    writeln!(buffered_writer, "  \"summary\": {{")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"unique_genomes\": {},",
        genome_list.len()
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"pairs_evaluated\": {},",
        pair_rows.len()
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "    \"cache_hits\": {},", cache_hits_count)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"prefiltered_pairs\": {},",
        prefiltered_count
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    write!(buffered_writer, "    \"status_counts\": ")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    write_counts_json_object(&mut buffered_writer, &status_counts, 4, ",")?;
    write!(buffered_writer, "    \"qc_flag_counts\": ")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    write_counts_json_object(&mut buffered_writer, &qc_flag_counts, 4, ",")?;
    writeln!(
        buffered_writer,
        "    \"total_elapsed_ms\": {}",
        run_timings.total_elapsed_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  }},").map_err(|io_error| format!("Write error: {}", io_error))?;

    writeln!(buffered_writer, "  \"timings_ms\": {{")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"fasta_qc_ms\": {},",
        run_timings.fasta_qc_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"skani_ms\": {},",
        run_timings.skani_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"makedb_ms\": {},",
        run_timings.makedb_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"blastn_stream_ms_sum\": {},",
        run_timings.blastn_stream_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"align_ms_sum\": {},",
        run_timings.blastn_stream_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"hsp_trim_ms_sum\": {},",
        run_timings.hsp_trim_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"bootstrap_ms_sum\": {}",
        run_timings.bootstrap_milliseconds
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  }},").map_err(|io_error| format!("Write error: {}", io_error))?;

    writeln!(buffered_writer, "  \"genomes\": [")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    for (genome_index, genome_qc) in genome_list.iter().enumerate() {
        let trailing_comma = if genome_index + 1 < genome_list.len() {
            ","
        } else {
            ""
        };
        writeln!(buffered_writer, "    {{")
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"label\": \"{}\",",
            escape_json_string(&genome_qc.label)
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"input_path\": \"{}\",",
            escape_json_string(&genome_qc.input_path)
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"file_sha256\": \"{}\",",
            genome_qc.file_sha256
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"genome_sha256\": \"{}\",",
            genome_qc.genome_sha256
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"n_contigs\": {},",
            genome_qc.contig_count
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"total_len\": {},",
            genome_qc.total_length
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"acgt_len\": {},",
            genome_qc.unambiguous_length
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"ambig_len\": {},",
            genome_qc.ambiguous_length
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"gc_pct\": {:.6},",
            genome_qc.gc_percentage
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"contig_n50\": {},",
            genome_qc.contig_n50
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(
            buffered_writer,
            "      \"longest_contig\": {}",
            genome_qc.longest_contig
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        writeln!(buffered_writer, "    }}{}", trailing_comma)
            .map_err(|io_error| format!("Write error: {}", io_error))?;
    }
    writeln!(buffered_writer, "  ]").map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "}}").map_err(|io_error| format!("Write error: {}", io_error))?;

    buffered_writer
        .flush()
        .map_err(|io_error| format!("Flush error: {}", io_error))?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_evaluate_qc_flags_none_when_clean() {
        let thresholds = QualityControlThresholds::default();
        let clean_flags = evaluate_qc_flags(
            "OK",
            3_000_000,
            3_200_000,
            0.35,
            Some(0.62),
            Some(1_900_000.0),
            Some(96.4),
            Some(61.0),
            Some(58.0),
            &thresholds,
        );
        assert_eq!(clean_flags, "NONE");
    }

    #[test]
    fn test_evaluate_qc_flags_sorted_multi_flag_emission() {
        let thresholds = QualityControlThresholds {
            minimum_mean_coverage: 0.05,
            minimum_hsp_total_bp: 50_000,
        };
        let combined_flags = evaluate_qc_flags(
            "OK",
            6_000_000,
            2_500_000,
            2.49,
            Some(0.012),
            Some(48_000.0),
            Some(100.0),
            Some(1.35),
            Some(1.00),
            &thresholds,
        );
        assert_eq!(
            combined_flags,
            "DELTA_GC_GT_1PCT;LOW_COVERAGE_D4_UNRELIABLE;SIZE_ASYMMETRY_GT_2X;SKANI_HIGH_ANI_LOW_AF"
        );
    }

    #[test]
    fn test_evaluate_qc_flags_min_hsp_total_bp_and_prefiltered_behavior() {
        let thresholds = QualityControlThresholds {
            minimum_mean_coverage: 0.05,
            minimum_hsp_total_bp: 100_000,
        };
        let hsp_floor_flags = evaluate_qc_flags(
            "OK",
            500_000,
            500_000,
            0.20,
            Some(0.18),
            Some(90_000.0),
            None,
            None,
            None,
            &thresholds,
        );
        assert_eq!(hsp_floor_flags, "LOW_COVERAGE_D4_UNRELIABLE");

        let prefiltered_flags = evaluate_qc_flags(
            "PREFILTERED_BELOW_AF_CUTOFF",
            2_000_000,
            1_800_000,
            2.49,
            None,
            None,
            Some(100.0),
            Some(1.35),
            Some(1.00),
            &thresholds,
        );
        assert_eq!(
            prefiltered_flags,
            "DELTA_GC_GT_1PCT;SKANI_HIGH_ANI_LOW_AF"
        );
    }
}
