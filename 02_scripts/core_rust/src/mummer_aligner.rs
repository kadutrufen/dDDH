//! Reciprocal MUMmer4 (`nucmer`) alignment engine and exact `.delta` parser.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::blast_aligner::DirectionalRunTiming;
use crate::hsp_trimming::{resolve_overlaps, HspLengthMetric, HspRecord, TrimMode};
use crate::sha256_digest::compute_sha256_string;

static NUCMER_TEMP_SEQUENCE: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct MummerConfig {
    pub nucmer_binary: PathBuf,
    pub threads_per_worker: u32,
    pub trim_mode: TrimMode,
    pub length_metric: HspLengthMetric,
    pub minimum_hsp_length: u64,
}

impl MummerConfig {
    /// Map BLAST-only BTOP trim modes to their interval-proportional counterparts
    /// because MUMmer `.delta` files do not encode base-by-base BTOP operations.
    pub fn resolve_effective_trim_mode(&self) -> TrimMode {
        match self.trim_mode {
            TrimMode::BtopExact => TrimMode::IntervalProportional,
            TrimMode::BtopQueryOnly => TrimMode::IntervalQueryOnly,
            other_mode => other_mode,
        }
    }

    pub fn build_alignment_parameter_string(&self) -> String {
        "engine=nucmer;mode=maxmatch".to_string()
    }

    pub fn build_parameter_string(&self) -> String {
        format!(
            "{};trim_mode={};len_metric={};min_hsp_len={}",
            self.build_alignment_parameter_string(),
            self.resolve_effective_trim_mode().as_str(),
            self.length_metric.as_str(),
            self.minimum_hsp_length
        )
    }

    pub fn compute_parameter_hash(&self) -> String {
        compute_sha256_string(&self.build_parameter_string())
    }
}

pub fn query_nucmer_version(binary_path: &Path) -> String {
    match Command::new(binary_path).arg("--version").output() {
        Ok(command_output) => {
            let stdout_text = String::from_utf8_lossy(&command_output.stdout);
            if let Some(first_line) = stdout_text
                .lines()
                .find(|candidate_line| !candidate_line.trim().is_empty())
            {
                return first_line.trim().to_string();
            }
            let stderr_text = String::from_utf8_lossy(&command_output.stderr);
            if let Some(first_line) = stderr_text
                .lines()
                .find(|candidate_line| !candidate_line.trim().is_empty())
            {
                return first_line.trim().to_string();
            }
            "unknown".to_string()
        }
        Err(_) => "unknown".to_string(),
    }
}

struct NucmerTempDir {
    directory_path: PathBuf,
}

impl NucmerTempDir {
    fn new() -> Result<Self, String> {
        let sequence_number = NUCMER_TEMP_SEQUENCE.fetch_add(1, Ordering::Relaxed);
        let temp_path = env::temp_dir().join(format!(
            "dddh_nucmer_{}_{}",
            std::process::id(),
            sequence_number
        ));
        if temp_path.exists() {
            let _remove_result = fs::remove_dir_all(&temp_path);
        }
        fs::create_dir_all(&temp_path).map_err(|io_error| {
            format!(
                "Failed creating nucmer temp dir {}: {}",
                temp_path.display(),
                io_error
            )
        })?;
        Ok(Self {
            directory_path: temp_path,
        })
    }
}

impl Drop for NucmerTempDir {
    fn drop(&mut self) {
        let _remove_result = fs::remove_dir_all(&self.directory_path);
    }
}

fn resolve_absolute_path(input_path: &Path) -> PathBuf {
    if let Ok(canonical_path) = fs::canonicalize(input_path) {
        return canonical_path;
    }
    if input_path.is_absolute() {
        return input_path.to_path_buf();
    }
    match env::current_dir() {
        Ok(working_directory) => working_directory.join(input_path),
        Err(_) => input_path.to_path_buf(),
    }
}

struct PendingDeltaAlignment {
    query_contig_id: String,
    subject_contig_id: String,
    query_start: u64,
    query_end: u64,
    subject_start: u64,
    subject_end: u64,
    total_errors: u64,
    query_gap_columns: u64,
    subject_gap_columns: u64,
}

fn finalize_delta_alignment(pending: PendingDeltaAlignment) -> Result<HspRecord, String> {
    let query_span = pending.query_start.abs_diff(pending.query_end) + 1;
    let subject_span = pending.subject_start.abs_diff(pending.subject_end) + 1;
    let query_alignment_columns = query_span + pending.query_gap_columns;
    let subject_alignment_columns = subject_span + pending.subject_gap_columns;

    if query_alignment_columns != subject_alignment_columns {
        return Err(format!(
            "Malformed NUCMER delta alignment for {} vs {}: query span + query gaps ({}) != subject span + subject gaps ({})",
            pending.query_contig_id,
            pending.subject_contig_id,
            query_alignment_columns,
            subject_alignment_columns
        ));
    }

    let alignment_length = query_alignment_columns;
    let identical_count = alignment_length.saturating_sub(pending.total_errors);
    let percent_identity = if alignment_length > 0 {
        100.0 * (identical_count as f64) / (alignment_length as f64)
    } else {
        0.0
    };
    let bit_score =
        (2.0 * (identical_count as f64) - 3.0 * (pending.total_errors as f64)).max(0.0);

    Ok(HspRecord {
        query_contig_id: pending.query_contig_id,
        subject_contig_id: pending.subject_contig_id,
        percent_identity,
        alignment_length,
        query_start: pending.query_start,
        query_end: pending.query_end,
        subject_start: pending.subject_start,
        subject_end: pending.subject_end,
        expect_value: 0.0,
        bit_score,
        identical_count,
        btop_operations: None,
    })
}

/// Parse a MUMmer4 `nucmer` `.delta` file directly into `HspRecord`s without lossy
/// `show-coords` percentage rounding. Sequence 1 in `.delta` is query; sequence 2 is subject.
pub fn parse_nucmer_delta_text(delta_text: &str) -> Result<Vec<HspRecord>, String> {
    let mut delta_lines = delta_text.lines();
    let _header_paths_line = delta_lines
        .next()
        .ok_or_else(|| "Empty NUCMER delta output (missing file-paths header)".to_string())?;
    let alignment_type_line = delta_lines
        .next()
        .ok_or_else(|| "Malformed NUCMER delta output (missing NUCMER header line)".to_string())?;
    if alignment_type_line.trim() != "NUCMER" {
        return Err(format!(
            "Unsupported MUMmer delta header '{}'; expected 'NUCMER'",
            alignment_type_line.trim()
        ));
    }

    let mut parsed_records: Vec<HspRecord> = Vec::new();
    let mut current_query_contig: Option<String> = None;
    let mut current_subject_contig: Option<String> = None;
    let mut active_alignment: Option<PendingDeltaAlignment> = None;

    for (zero_based_index, raw_line) in delta_lines.enumerate() {
        let trimmed_line = raw_line.trim();
        if trimmed_line.is_empty() {
            continue;
        }
        let line_number = zero_based_index + 3;

        if let Some(mut pending) = active_alignment.take() {
            let indel_offset: i64 = trimmed_line.parse().map_err(|parse_error| {
                format!(
                    "Invalid delta indel integer '{}' at line {}: {}",
                    trimmed_line, line_number, parse_error
                )
            })?;
            if indel_offset == 0 {
                parsed_records.push(finalize_delta_alignment(pending)?);
            } else {
                if indel_offset < 0 {
                    pending.query_gap_columns += 1;
                } else {
                    pending.subject_gap_columns += 1;
                }
                active_alignment = Some(pending);
            }
            continue;
        }

        if let Some(contig_header_text) = trimmed_line.strip_prefix('>') {
            let header_tokens: Vec<&str> = contig_header_text.split_whitespace().collect();
            if header_tokens.len() < 4 {
                return Err(format!(
                    "Malformed NUCMER contig header '{}' at line {}",
                    trimmed_line, line_number
                ));
            }
            current_query_contig = Some(header_tokens[0].to_string());
            current_subject_contig = Some(header_tokens[1].to_string());
            continue;
        }

        let query_contig_id = current_query_contig.clone().ok_or_else(|| {
            format!(
                "NUCMER alignment header at line {} appeared before any contig header",
                line_number
            )
        })?;
        let subject_contig_id = current_subject_contig.clone().ok_or_else(|| {
            format!(
                "NUCMER alignment header at line {} appeared before any contig header",
                line_number
            )
        })?;

        let coordinate_tokens: Vec<&str> = trimmed_line.split_whitespace().collect();
        if coordinate_tokens.len() < 7 {
            return Err(format!(
                "Expected 7 integers in NUCMER alignment header at line {}, got {}: '{}'",
                line_number,
                coordinate_tokens.len(),
                trimmed_line
            ));
        }

        let parse_coord = |token_index: usize, field_name: &str| -> Result<u64, String> {
            coordinate_tokens[token_index]
                .parse::<u64>()
                .map_err(|parse_error| {
                    format!(
                        "Invalid {} '{}' at NUCMER delta line {}: {}",
                        field_name, coordinate_tokens[token_index], line_number, parse_error
                    )
                })
        };

        let query_start = parse_coord(0, "query_start")?;
        let query_end = parse_coord(1, "query_end")?;
        let subject_start = parse_coord(2, "subject_start")?;
        let subject_end = parse_coord(3, "subject_end")?;
        let total_errors = parse_coord(4, "total_errors")?;
        let _sim_errors = parse_coord(5, "sim_errors")?;
        let _stop_codons = parse_coord(6, "stop_codons")?;

        active_alignment = Some(PendingDeltaAlignment {
            query_contig_id,
            subject_contig_id,
            query_start,
            query_end,
            subject_start,
            subject_end,
            total_errors,
            query_gap_columns: 0,
            subject_gap_columns: 0,
        });
    }

    if active_alignment.is_some() {
        return Err("Unterminated NUCMER delta alignment record before EOF".to_string());
    }

    Ok(parsed_records)
}

/// Execute `nucmer --maxmatch` for one directional pair (`query_fasta_path -> subject_fasta_path`)
/// inside an isolated RAII temp directory and resolve HSP overlaps via `hsp_trimming`.
pub fn run_nucmer_directional(
    query_fasta_path: &Path,
    subject_fasta_path: &Path,
    mummer_config: &MummerConfig,
) -> Result<DirectionalRunTiming, String> {
    let temp_guard = NucmerTempDir::new()?;
    let output_prefix = temp_guard.directory_path.join("alignment");
    let delta_file_path = temp_guard.directory_path.join("alignment.delta");

    let absolute_nucmer_binary = resolve_absolute_path(&mummer_config.nucmer_binary);
    let absolute_query_fasta = resolve_absolute_path(query_fasta_path);
    let absolute_subject_fasta = resolve_absolute_path(subject_fasta_path);

    let align_timer = Instant::now();
    let command_output = Command::new(&absolute_nucmer_binary)
        .current_dir(&temp_guard.directory_path)
        .arg("--maxmatch")
        .arg("--threads")
        .arg(mummer_config.threads_per_worker.to_string())
        .arg("-p")
        .arg(&output_prefix)
        .arg(&absolute_query_fasta)
        .arg(&absolute_subject_fasta)
        .output()
        .map_err(|io_error| format!("Failed spawning nucmer: {}", io_error))?;

    if !command_output.status.success() {
        return Err(format!(
            "nucmer exited with status {:?}: {}",
            command_output.status.code(),
            String::from_utf8_lossy(&command_output.stderr).trim()
        ));
    }

    let delta_text = fs::read_to_string(&delta_file_path).map_err(|io_error| {
        format!(
            "Failed reading nucmer delta output {}: {}",
            delta_file_path.display(),
            io_error
        )
    })?;
    let hsp_records = parse_nucmer_delta_text(&delta_text)?;
    let align_milliseconds = align_timer.elapsed().as_millis();

    let trim_timer = Instant::now();
    let directional_stats = resolve_overlaps(
        &hsp_records,
        mummer_config.resolve_effective_trim_mode(),
        mummer_config.length_metric,
        mummer_config.minimum_hsp_length,
    )?;
    let hsp_trim_milliseconds = trim_timer.elapsed().as_millis();

    Ok(DirectionalRunTiming {
        stats: directional_stats,
        blastn_stream_milliseconds: align_milliseconds,
        hsp_trim_milliseconds,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blast_aligner::BlastConfig;

    #[test]
    fn test_parse_nucmer_delta_exact_indels_and_reverse_strand() {
        let sample_delta = "\
/tmp/first.fna /tmp/second.fna
NUCMER
>c000001 c000002 300 303
1 300 1 303 4 4 0
-100
-1
-1
0
1 300 301 1 5 5 0
-201
42
-1
0
";
        let records = parse_nucmer_delta_text(sample_delta).unwrap();
        assert_eq!(records.len(), 2);

        let forward_hsp = &records[0];
        assert_eq!(forward_hsp.query_contig_id, "c000001");
        assert_eq!(forward_hsp.subject_contig_id, "c000002");
        assert_eq!(forward_hsp.alignment_length, 303);
        assert_eq!(forward_hsp.identical_count, 299);
        assert!(!forward_hsp.is_subject_reversed());
        assert!(forward_hsp.btop_operations.is_none());

        let reverse_hsp = &records[1];
        assert!(reverse_hsp.is_subject_reversed());
        assert_eq!(reverse_hsp.query_start, 1);
        assert_eq!(reverse_hsp.query_end, 300);
        assert_eq!(reverse_hsp.subject_start, 301);
        assert_eq!(reverse_hsp.subject_end, 1);
        assert_eq!(reverse_hsp.alignment_length, 302);
        assert_eq!(reverse_hsp.identical_count, 297);
    }

    #[test]
    fn test_parse_nucmer_delta_rejects_invalid_headers_and_spans() {
        let promer_delta = "/tmp/a.faa /tmp/b.faa\nPROMER\n";
        assert!(parse_nucmer_delta_text(promer_delta).is_err());

        let mismatched_delta = "/tmp/a.fna /tmp/b.fna\nNUCMER\n>c1 c2 100 105\n1 100 1 105 0 0 0\n0\n";
        assert!(parse_nucmer_delta_text(mismatched_delta).is_err());
    }

    #[test]
    fn test_mummer_param_hash_distinct_from_blast_and_honors_effective_trim() {
        let mummer_from_btop = MummerConfig {
            nucmer_binary: PathBuf::from("nucmer"),
            threads_per_worker: 1,
            trim_mode: TrimMode::BtopExact,
            length_metric: HspLengthMetric::MeanSpan,
            minimum_hsp_length: 1,
        };
        let mummer_interval = MummerConfig {
            nucmer_binary: PathBuf::from("nucmer"),
            threads_per_worker: 1,
            trim_mode: TrimMode::IntervalProportional,
            length_metric: HspLengthMetric::MeanSpan,
            minimum_hsp_length: 1,
        };
        assert_eq!(
            mummer_from_btop.resolve_effective_trim_mode(),
            TrimMode::IntervalProportional
        );
        assert_eq!(
            mummer_from_btop.compute_parameter_hash(),
            mummer_interval.compute_parameter_hash()
        );

        let blast_interval = BlastConfig {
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
            trim_mode: TrimMode::IntervalProportional,
            length_metric: HspLengthMetric::MeanSpan,
            minimum_hsp_length: 1,
            hsp_cache_dir: None,
        };
        assert_ne!(
            mummer_interval.compute_parameter_hash(),
            blast_interval.compute_parameter_hash()
        );
    }
}
