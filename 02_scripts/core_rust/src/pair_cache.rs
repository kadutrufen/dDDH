//! Content-addressed lock-free JSON pair result cache.

use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::hsp_trimming::BootstrapMetrics;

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
    pub bootstrap_replicates: usize,
    pub bootstrap_metrics: Option<BootstrapMetrics>,
}

pub fn build_pair_cache_path(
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
    requested_bootstrap_replicates: usize,
) -> Option<CachedPairRecord> {
    let record_path = build_pair_cache_path(cache_directory, pair_identifier, parameter_hash);
    let json_text = fs::read_to_string(&record_path).ok()?;
    let parsed_record = parse_cached_json(&json_text)?;
    if requested_bootstrap_replicates > 0
        && (parsed_record.bootstrap_replicates != requested_bootstrap_replicates
            || parsed_record.bootstrap_metrics.is_none())
    {
        return None;
    }
    Some(parsed_record)
}

pub fn write_pair_cache(
    cache_directory: &Path,
    cached_record: &CachedPairRecord,
) -> Result<(), String> {
    let record_path = build_pair_cache_path(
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

    let bootstrap_json_section = match cached_record.bootstrap_metrics {
        Some(boot_vals) => format!(
            "  \"bootstrap_replicates\": {},\n\
             \x20 \"d0_boot_low\": {:.12},\n\
             \x20 \"d0_boot_high\": {:.12},\n\
             \x20 \"d4_boot_low\": {:.12},\n\
             \x20 \"d4_boot_high\": {:.12},\n\
             \x20 \"d4_boot_sd\": {:.12},\n\
             \x20 \"d6_boot_low\": {:.12},\n\
             \x20 \"d6_boot_high\": {:.12}\n",
            cached_record.bootstrap_replicates,
            boot_vals.d0_boot_low,
            boot_vals.d0_boot_high,
            boot_vals.d4_boot_low,
            boot_vals.d4_boot_high,
            boot_vals.d4_boot_sd,
            boot_vals.d6_boot_low,
            boot_vals.d6_boot_high,
        ),
        None => format!(
            "  \"bootstrap_replicates\": {}\n",
            cached_record.bootstrap_replicates
        ),
    };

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
         \x20 \"trim_mode\": \"{}\",\n\
         {}}}\n",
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
        bootstrap_json_section,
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

fn parse_optional_float(json_text: &str, field_key: &str) -> Option<f64> {
    extract_json_field(json_text, field_key).and_then(|raw_value| raw_value.parse::<f64>().ok())
}

fn parse_cached_json(json_text: &str) -> Option<CachedPairRecord> {
    let bootstrap_replicates = extract_json_field(json_text, "bootstrap_replicates")
        .and_then(|raw_value| raw_value.parse::<usize>().ok())
        .unwrap_or(0);
    let bootstrap_metrics = match (
        parse_optional_float(json_text, "d0_boot_low"),
        parse_optional_float(json_text, "d0_boot_high"),
        parse_optional_float(json_text, "d4_boot_low"),
        parse_optional_float(json_text, "d4_boot_high"),
        parse_optional_float(json_text, "d4_boot_sd"),
        parse_optional_float(json_text, "d6_boot_low"),
        parse_optional_float(json_text, "d6_boot_high"),
    ) {
        (
            Some(d0_boot_low),
            Some(d0_boot_high),
            Some(d4_boot_low),
            Some(d4_boot_high),
            Some(d4_boot_sd),
            Some(d6_boot_low),
            Some(d6_boot_high),
        ) => Some(BootstrapMetrics {
            d0_boot_low,
            d0_boot_high,
            d4_boot_low,
            d4_boot_high,
            d4_boot_sd,
            d6_boot_low,
            d6_boot_high,
        }),
        _ => None,
    };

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
        bootstrap_replicates,
        bootstrap_metrics,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pair_cache_roundtrip_and_bootstrap_upgrade_check() {
        let cache_root = std::env::temp_dir().join(format!("dddh_cache_unit_{}", std::process::id()));
        if cache_root.exists() {
            let _remove_result = fs::remove_dir_all(&cache_root);
        }

        let base_record = CachedPairRecord {
            pair_identifier: "0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"
                .to_string(),
            parameter_hash: "fedcba9876543210".to_string(),
            first_genome_hash: "aaaa".to_string(),
            second_genome_hash: "bbbb".to_string(),
            distance_d0: 0.1,
            distance_d4: 0.05,
            distance_d6: 0.14,
            total_trimmed_length: 900.0,
            total_identical_bases: 855.0,
            raw_hsp_count: 5,
            trimmed_hsp_count: 4,
            first_genome_coverage: 0.9,
            second_genome_coverage: 0.9,
            mean_coverage: 0.9,
            hsp_identity_percentage: 95.0,
            delta_gc_percent: 0.2,
            alignment_engine: "blastn:blastn".to_string(),
            trim_mode: "btop_exact".to_string(),
            bootstrap_replicates: 0,
            bootstrap_metrics: None,
        };
        write_pair_cache(&cache_root, &base_record).unwrap();

        assert!(read_pair_cache(
            &cache_root,
            &base_record.pair_identifier,
            &base_record.parameter_hash,
            0
        )
        .is_some());
        assert!(read_pair_cache(
            &cache_root,
            &base_record.pair_identifier,
            &base_record.parameter_hash,
            100
        )
        .is_none());

        let upgraded_record = CachedPairRecord {
            bootstrap_replicates: 100,
            bootstrap_metrics: Some(BootstrapMetrics {
                d0_boot_low: 0.08,
                d0_boot_high: 0.12,
                d4_boot_low: 0.04,
                d4_boot_high: 0.06,
                d4_boot_sd: 0.005,
                d6_boot_low: 0.12,
                d6_boot_high: 0.16,
            }),
            ..base_record
        };
        write_pair_cache(&cache_root, &upgraded_record).unwrap();

        let reloaded = read_pair_cache(
            &cache_root,
            &upgraded_record.pair_identifier,
            &upgraded_record.parameter_hash,
            100,
        )
        .unwrap();
        assert_eq!(reloaded.bootstrap_replicates, 100);
        assert!(reloaded.bootstrap_metrics.is_some());
        assert!(read_pair_cache(
            &cache_root,
            &upgraded_record.pair_identifier,
            &upgraded_record.parameter_hash,
            0
        )
        .is_some());

        let _cleanup_result = fs::remove_dir_all(&cache_root);
    }
}
