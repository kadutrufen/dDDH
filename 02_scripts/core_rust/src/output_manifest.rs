//! TSV result serialization, symmetric matrix writer, and JSON run manifest writer.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use crate::blast_aligner::BlastConfig;
use crate::fasta_parser::GenomeQualityControl;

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
    pub elapsed_milliseconds: u128,
    pub skani_ani: Option<f64>,
    pub skani_af_query: Option<f64>,
    pub skani_af_ref: Option<f64>,
}

#[derive(Clone, Debug, Default)]
pub struct RunTimings {
    pub total_elapsed_milliseconds: u128,
    pub fasta_qc_milliseconds: u128,
    pub skani_milliseconds: u128,
    pub makedb_milliseconds: u128,
    pub blastn_stream_milliseconds: u128,
    pub hsp_trim_milliseconds: u128,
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

pub fn write_tsv_results(
    output_path: &Path,
    pair_rows: &[PairOutputRow],
    include_skani_columns: bool,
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
        "pair_id\tquery_label\tref_label\thash_query\thash_ref\tlen_query\tlen_ref\tcontigs_query\tcontigs_ref\tgc_query\tgc_ref\tdelta_gc\td0\td4\td6\thsp_count_raw\thsp_count_trimmed\thsp_len_sum\tident_sum\tcov_query\tcov_ref\tmean_cov\thsp_ident_pct\tengine\ttrim_mode\tparam_hash\tcache_hit\tstatus\telapsed_ms"
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    if include_skani_columns {
        writeln!(buffered_writer, "\tskani_ani\tskani_af_query\tskani_af_ref")
            .map_err(|io_error| format!("Write error: {}", io_error))?;
    } else {
        writeln!(buffered_writer).map_err(|io_error| format!("Write error: {}", io_error))?;
    }

    for pair_row in pair_rows {
        write!(
            buffered_writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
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
            pair_row.elapsed_milliseconds,
        )
        .map_err(|io_error| format!("Write error: {}", io_error))?;
        if include_skani_columns {
            writeln!(
                buffered_writer,
                "\t{}\t{}\t{}",
                format_optional_float(pair_row.skani_ani, 4),
                format_optional_float(pair_row.skani_af_query, 4),
                format_optional_float(pair_row.skani_af_ref, 4),
            )
            .map_err(|io_error| format!("Write error: {}", io_error))?;
        } else {
            writeln!(buffered_writer).map_err(|io_error| format!("Write error: {}", io_error))?;
        }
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

pub fn write_run_manifest(
    output_path: &Path,
    execution_mode: &str,
    output_tsv_path: &Path,
    cache_directory: &Path,
    use_cache: bool,
    worker_jobs: usize,
    blastn_version: &str,
    makeblastdb_version: &str,
    skani_version: Option<&str>,
    ani_enabled: bool,
    prefilter_ani_cutoff: f64,
    blast_config: &BlastConfig,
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
        .filter(|pair_row| pair_row.status == "PREFILTERED_BELOW_ANI_CUTOFF")
        .count();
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
    writeln!(
        buffered_writer,
        "  \"blastn_version\": \"{}\",",
        escape_json_string(blastn_version)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"makeblastdb_version\": \"{}\",",
        escape_json_string(makeblastdb_version)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "  \"skani_version\": {},",
        skani_version
            .map(|version_str| format!("\"{}\"", escape_json_string(version_str)))
            .unwrap_or_else(|| "null".to_string())
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  \"parallelism\": {{")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "    \"workers\": {},", worker_jobs)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"threads_per_blast\": {},",
        blast_config.threads_per_blast
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"total_threads_budget\": {}",
        worker_jobs * (blast_config.threads_per_blast as usize)
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "  }},").map_err(|io_error| format!("Write error: {}", io_error))?;

    writeln!(buffered_writer, "  \"parameters\": {{")
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"param_hash\": \"{}\",",
        blast_config.parameter_hash()
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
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
    writeln!(
        buffered_writer,
        "    \"trim_mode\": \"{}\",",
        blast_config.trim_mode.as_str()
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"hsp_len_metric\": \"{}\",",
        blast_config.length_metric.as_str()
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"min_hsp_len\": {},",
        blast_config.minimum_hsp_length
    )
    .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(buffered_writer, "    \"ani_enabled\": {},", ani_enabled)
        .map_err(|io_error| format!("Write error: {}", io_error))?;
    writeln!(
        buffered_writer,
        "    \"prefilter_ani\": {:.4}",
        prefilter_ani_cutoff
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
        "    \"hsp_trim_ms_sum\": {}",
        run_timings.hsp_trim_milliseconds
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
