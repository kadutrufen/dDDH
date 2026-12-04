//! Content-addressed lock-free JSON pair result cache.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

static CACHE_TEMP_SEQUENCE: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug)]
pub struct CachedPairRecord {
    pub pair_identifier: String,
    pub parameter_hash: String,
    pub first_genome_hash: String,
    pub second_genome_hash: String,
    pub distance_d0: f64,
    pub distance_d4: f64,
    pub distance_d6: f64,
    pub total_trimmed_length: f64,
    pub total_identical_bases: f64,
    pub raw_hsp_count: usize,
    pub trimmed_hsp_count: usize,
    pub first_genome_coverage: f64,
    pub second_genome_coverage: f64,
    pub mean_coverage: f64,
    pub hsp_identity_percentage: f64,
    pub delta_gc_percent: f64,
    pub alignment_engine: String,
    pub trim_mode: String,
}

pub fn pair_cache_path(
    cache_directory: &Path,
    pair_identifier: &str,
    parameter_hash: &str,
) -> PathBuf {
    let prefix = &pair_identifier[..2.min(pair_identifier.len())];
    cache_directory
        .join("pairs")
        .join(prefix)
        .join(format!("{}__{}.json", pair_identifier, parameter_hash))
}

pub fn read_pair_cache(
    cache_directory: &Path,
    pair_identifier: &str,
    parameter_hash: &str,
) -> Option<CachedPairRecord> {
    let record_path = pair_cache_path(cache_directory, pair_identifier, parameter_hash);
    let json_text = fs::read_to_string(&record_path).ok()?;
    parse_cached_json(&json_text)
}

pub fn write_pair_cache(
    cache_directory: &Path,
    cached_record: &CachedPairRecord,
) -> Result<(), String> {
    let record_path = pair_cache_path(
        cache_directory,
        &cached_record.pair_identifier,
        &cached_record.parameter_hash,
    );
    if let Some(parent_directory) = record_path.parent() {
        fs::create_dir_all(parent_directory).map_err(|io_error| {
            format!(
                "Failed creating cache dir {}: {}",
                parent_directory.display(),
                io_error
            )
        })?;
    }
    let sequence_number = CACHE_TEMP_SEQUENCE.fetch_add(1, Ordering::Relaxed);
    let temp_path =
        record_path.with_extension(format!("json.tmp.{}_{}", std::process::id(), sequence_number));

    let json_payload = format!(
        "{{\n\
         \x20 \"pair_id\": \"{}\",\n\
         \x20 \"param_hash\": \"{}\",\n\
         \x20 \"hash_g1\": \"{}\",\n\
         \x20 \"hash_g2\": \"{}\",\n\
         \x20 \"d0\": {:.12},\n\
         \x20 \"d4\": {:.12},\n\
         \x20 \"d6\": {:.12},\n\
         \x20 \"h_total\": {:.6},\n\
         \x20 \"i_total\": {:.6},\n\
         \x20 \"hsp_count_raw\": {},\n\
         \x20 \"hsp_count_trimmed\": {},\n\
         \x20 \"cov_g1\": {:.12},\n\
         \x20 \"cov_g2\": {:.12},\n\
         \x20 \"mean_cov\": {:.12},\n\
         \x20 \"hsp_ident_pct\": {:.12},\n\
         \x20 \"delta_gc\": {:.12},\n\
         \x20 \"engine\": \"{}\",\n\
         \x20 \"trim_mode\": \"{}\"\n\
         }}\n",
        cached_record.pair_identifier,
        cached_record.parameter_hash,
        cached_record.first_genome_hash,
        cached_record.second_genome_hash,
        cached_record.distance_d0,
        cached_record.distance_d4,
        cached_record.distance_d6,
        cached_record.total_trimmed_length,
        cached_record.total_identical_bases,
        cached_record.raw_hsp_count,
        cached_record.trimmed_hsp_count,
        cached_record.first_genome_coverage,
        cached_record.second_genome_coverage,
        cached_record.mean_coverage,
        cached_record.hsp_identity_percentage,
        cached_record.delta_gc_percent,
        cached_record.alignment_engine,
        cached_record.trim_mode,
    );

    fs::write(&temp_path, json_payload.as_bytes()).map_err(|io_error| {
        format!(
            "Failed writing temp cache {}: {}",
            temp_path.display(),
            io_error
        )
    })?;
    fs::rename(&temp_path, &record_path).map_err(|io_error| {
        format!(
            "Failed committing cache {}: {}",
            record_path.display(),
            io_error
        )
    })?;
    Ok(())
}

fn extract_json_field<'text>(json_text: &'text str, field_key: &str) -> Option<&'text str> {
    let search_pattern = format!("\"{}\":", field_key);
    let match_index = json_text.find(&search_pattern)?;
    let remaining_text = json_text[match_index + search_pattern.len()..].trim_start();
    if let Some(after_quote) = remaining_text.strip_prefix('"') {
        let closing_quote_index = after_quote.find('"')?;
        Some(&after_quote[..closing_quote_index])
    } else {
        let delimiter_index = remaining_text
            .find(|character: char| {
                character == ',' || character == '}' || character == '\n' || character == '\r'
            })
            .unwrap_or(remaining_text.len());
        Some(remaining_text[..delimiter_index].trim())
    }
}

fn parse_cached_json(json_text: &str) -> Option<CachedPairRecord> {
    Some(CachedPairRecord {
        pair_identifier: extract_json_field(json_text, "pair_id")?.to_string(),
        parameter_hash: extract_json_field(json_text, "param_hash")?.to_string(),
        first_genome_hash: extract_json_field(json_text, "hash_g1")?.to_string(),
        second_genome_hash: extract_json_field(json_text, "hash_g2")?.to_string(),
        distance_d0: extract_json_field(json_text, "d0")?.parse().ok()?,
        distance_d4: extract_json_field(json_text, "d4")?.parse().ok()?,
        distance_d6: extract_json_field(json_text, "d6")?.parse().ok()?,
        total_trimmed_length: extract_json_field(json_text, "h_total")?.parse().ok()?,
        total_identical_bases: extract_json_field(json_text, "i_total")?.parse().ok()?,
        raw_hsp_count: extract_json_field(json_text, "hsp_count_raw")?.parse().ok()?,
        trimmed_hsp_count: extract_json_field(json_text, "hsp_count_trimmed")?.parse().ok()?,
        first_genome_coverage: extract_json_field(json_text, "cov_g1")?.parse().ok()?,
        second_genome_coverage: extract_json_field(json_text, "cov_g2")?.parse().ok()?,
        mean_coverage: extract_json_field(json_text, "mean_cov")?.parse().ok()?,
        hsp_identity_percentage: extract_json_field(json_text, "hsp_ident_pct")?.parse().ok()?,
        delta_gc_percent: extract_json_field(json_text, "delta_gc")?.parse().ok()?,
        alignment_engine: extract_json_field(json_text, "engine")?.to_string(),
        trim_mode: extract_json_field(json_text, "trim_mode")?.to_string(),
    })
}
