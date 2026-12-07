#!/usr/bin/env bash
set -euo pipefail

# run_parameter_sensitivity_sweep.sh — Sweep GGDC/BLAST+ parameter dimensions across
# either a curated batch manifest (--manifest-in, recommended) or a small genome directory (--inputs),
# and quantify d0, d4, d6 deltas vs. baseline settings.

INPUT_GENOME_DIR=""
MANIFEST_INPUT=""
OUTPUT_DIR=""
EXTERNAL_HSP_CACHE_DIR=""
OVERVIEW_OUT_TSV=""
SUMMARY_OUT_TSV=""
STRATUM_OUT_TSV=""
SELECTED_PROFILES_CSV="all"
REUSE_EXISTING_PROFILES=0
WORKER_JOBS=10
ALLOW_LARGE_ALL_VS_ALL=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --inputs)
      INPUT_GENOME_DIR="$2"
      shift 2
      ;;
    --manifest-in)
      MANIFEST_INPUT="$2"
      shift 2
      ;;
    --out-dir)
      OUTPUT_DIR="$2"
      shift 2
      ;;
    --hsp-cache-dir)
      EXTERNAL_HSP_CACHE_DIR="$2"
      shift 2
      ;;
    --profiles)
      SELECTED_PROFILES_CSV="$2"
      shift 2
      ;;
    --reuse-existing-profiles)
      REUSE_EXISTING_PROFILES=1
      shift
      ;;
    --overview-out)
      OVERVIEW_OUT_TSV="$2"
      shift 2
      ;;
    --summary-out)
      SUMMARY_OUT_TSV="$2"
      shift 2
      ;;
    --stratum-out)
      STRATUM_OUT_TSV="$2"
      shift 2
      ;;
    --jobs)
      WORKER_JOBS="$2"
      shift 2
      ;;
    --allow-large-all-vs-all)
      ALLOW_LARGE_ALL_VS_ALL=1
      shift
      ;;
    *)
      echo "Unknown option: $1 (supported: --manifest-in <tsv> | --inputs <dir> --out-dir <dir> --jobs <N> [--hsp-cache-dir <dir>] [--profiles <csv>] [--reuse-existing-profiles] [--overview-out <tsv>] [--summary-out <tsv>] [--stratum-out <tsv>])" >&2
      exit 1
      ;;
  esac
done

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUTPUT_DIR="${OUTPUT_DIR:-${REPO_ROOT}/04_results/pilot_bacterial_genomes}"
OVERVIEW_OUT_TSV="${OVERVIEW_OUT_TSV:-${OUTPUT_DIR}/parameter_sensitivity_overview.tsv}"
SUMMARY_OUT_TSV="${SUMMARY_OUT_TSV:-${OUTPUT_DIR}/parameter_sensitivity_summary.tsv}"
STRATUM_OUT_TSV="${STRATUM_OUT_TSV:-${OUTPUT_DIR}/parameter_sensitivity_by_stratum.tsv}"
SWEEP_TMP_DIR="${OUTPUT_DIR}/sweep_runs"
PROFILES_DIR="${OUTPUT_DIR}/sweep_profiles"
HSP_CACHE_DIR="${EXTERNAL_HSP_CACHE_DIR:-${SWEEP_TMP_DIR}/hsp_cache}"

if [[ -n "${MANIFEST_INPUT}" ]]; then
  if [[ ! -f "${MANIFEST_INPUT}" ]]; then
    echo "ERROR: --manifest-in file not found: ${MANIFEST_INPUT}" >&2
    exit 1
  fi
else
  INPUT_GENOME_DIR="${INPUT_GENOME_DIR:-${REPO_ROOT}/01_data/bacterial_genomes}"
  if [[ ! -d "${INPUT_GENOME_DIR}" ]]; then
    echo "ERROR: --inputs directory not found: ${INPUT_GENOME_DIR}" >&2
    exit 1
  fi
  FASTA_FILE_COUNT="$(find "${INPUT_GENOME_DIR}" -maxdepth 1 -type f \( -name '*.fa' -o -name '*.fna' -o -name '*.fasta' -o -name '*.fas' -o -name '*.fa.gz' -o -name '*.fna.gz' -o -name '*.fasta.gz' -o -name '*.fas.gz' \) | wc -l)"
  if [[ "${FASTA_FILE_COUNT}" -gt 50 && "${ALLOW_LARGE_ALL_VS_ALL}" -ne 1 ]]; then
    echo "SAFETY BLOCK: '${INPUT_GENOME_DIR}' contains ${FASTA_FILE_COUNT} FASTA files (> 50). Use --manifest-in <curated_pairs.tsv> instead of all-vs-all (or pass --allow-large-all-vs-all explicitly)." >&2
    exit 1
  fi
fi

mkdir -p "${OUTPUT_DIR}" "${PROFILES_DIR}" "${SWEEP_TMP_DIR}" "$(dirname "${OVERVIEW_OUT_TSV}")" "$(dirname "${SUMMARY_OUT_TSV}")" "$(dirname "${STRATUM_OUT_TSV}")"

DDDH_BIN="$(command -v dddh-core 2>/dev/null || echo "${REPO_ROOT}/02_scripts/core_rust/target/release/dddh-core")"
if [[ ! -x "${DDDH_BIN}" ]]; then
  echo "ERROR: dddh-core binary not found on PATH or at ${DDDH_BIN}" >&2
  exit 1
fi

should_run_profile() {
  local target_profile="$1"
  if [[ "${SELECTED_PROFILES_CSV}" == "all" ]]; then
    return 0
  fi
  local normalized_list=",${SELECTED_PROFILES_CSV// /},"
  if [[ "${normalized_list}" == *",${target_profile},"* ]]; then
    return 0
  fi
  return 1
}

run_sweep_profile() {
  local profile_name="$1"
  shift
  if ! should_run_profile "${profile_name}"; then
    return 0
  fi
  local profile_tsv="${PROFILES_DIR}/${profile_name}.tsv"
  local profile_manifest="${PROFILES_DIR}/${profile_name}.manifest.json"
  if [[ "${REUSE_EXISTING_PROFILES}" -eq 1 && -s "${profile_tsv}" && -s "${profile_manifest}" ]]; then
    echo "[sweep] Reusing existing profile '${profile_name}' (${profile_tsv})"
    return 0
  fi
  echo "[sweep] Running profile '${profile_name}'..."
  if [[ -n "${MANIFEST_INPUT}" ]]; then
    "${DDDH_BIN}" batch \
      --manifest-in "${MANIFEST_INPUT}" \
      --hsp-cache-dir "${HSP_CACHE_DIR}" \
      --no-cache \
      --jobs "${WORKER_JOBS}" \
      --threads-per-blast 1 \
      --out "${profile_tsv}" \
      --manifest "${profile_manifest}" \
      "$@"
  else
    "${DDDH_BIN}" all-vs-all \
      --inputs "${INPUT_GENOME_DIR}" \
      --hsp-cache-dir "${HSP_CACHE_DIR}" \
      --no-cache \
      --jobs "${WORKER_JOBS}" \
      --threads-per-blast 1 \
      --out "${profile_tsv}" \
      --manifest "${profile_manifest}" \
      "$@"
  fi
}

cleanup_hsp_cache() {
  if [[ -z "${EXTERNAL_HSP_CACHE_DIR}" ]]; then
    rm -rf "${SWEEP_TMP_DIR}/hsp_cache"
  fi
}
trap cleanup_hsp_cache EXIT

run_sweep_profile "baseline" \
  --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "word_size_28" \
  --word-size 28 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "word_size_38" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "word_size_46" \
  --word-size 46 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "dust_soft_20_64_1" \
  --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "word_size_38_dust_soft" \
  --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "trim_btop_query_only" \
  --dust no --soft-masking false --trim-mode btop_query_only --hsp-len-metric mean_span

run_sweep_profile "trim_interval_proportional" \
  --dust no --soft-masking false --trim-mode interval_proportional --hsp-len-metric mean_span

run_sweep_profile "len_metric_query_span" \
  --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric query_span

run_sweep_profile "len_metric_aln_len" \
  --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len

run_sweep_profile "engine_nucmer" \
  --engine nucmer --trim-mode interval_proportional --hsp-len-metric mean_span

Rscript - "${PROFILES_DIR}" "${SUMMARY_OUT_TSV}" "${OVERVIEW_OUT_TSV}" "${MANIFEST_INPUT}" "${STRATUM_OUT_TSV}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

cli_args <- commandArgs(trailingOnly = TRUE)
profiles_dir <- cli_args[1]
summary_tsv_path <- cli_args[2]
overview_tsv_path <- cli_args[3]
manifest_input_path <- cli_args[4]
stratum_tsv_path <- cli_args[5]

strip_fasta_extension <- function(input_paths) {
  base_names <- basename(as.character(input_paths))
  sub("\\.(fa|fna|fasta|fas)(\\.gz)?$", "", base_names, ignore.case = TRUE)
}

build_canonical_pair_key <- function(query_labels, reference_labels) {
  clean_query <- strip_fasta_extension(query_labels)
  clean_reference <- strip_fasta_extension(reference_labels)
  ifelse(
    clean_query <= clean_reference,
    paste0(clean_query, "||", clean_reference),
    paste0(clean_reference, "||", clean_query)
  )
}

manifest_stratum_map <- NULL
if (nzchar(manifest_input_path) && file.exists(manifest_input_path)) {
  manifest_table <- fread(manifest_input_path)
  if (all(c("fasta_a", "fasta_b", "stratum") %in% names(manifest_table))) {
    manifest_table[, .pair_key := build_canonical_pair_key(fasta_a, fasta_b)]
    manifest_stratum_map <- unique(manifest_table[, .(.pair_key, stratum)], by = ".pair_key")
  }
}

canonical_profile_names <- c(
  "baseline",
  "word_size_28",
  "word_size_38",
  "word_size_46",
  "dust_soft_20_64_1",
  "word_size_38_dust_soft",
  "trim_btop_query_only",
  "trim_interval_proportional",
  "len_metric_query_span",
  "len_metric_aln_len",
  "engine_nucmer"
)

profile_exists <- vapply(canonical_profile_names, function(candidate_name) {
  file.exists(file.path(profiles_dir, paste0(candidate_name, ".tsv"))) &&
    file.exists(file.path(profiles_dir, paste0(candidate_name, ".manifest.json")))
}, logical(1))
profile_names <- canonical_profile_names[profile_exists]

if (!"baseline" %in% profile_names) {
  stop(sprintf("Missing baseline.tsv and baseline.manifest.json in %s", profiles_dir))
}

baseline_table <- fread(file.path(profiles_dir, "baseline.tsv"))
baseline_subset <- baseline_table[, .(
  pair_id,
  query_label,
  ref_label,
  baseline_d0 = d0,
  baseline_d4 = d4,
  baseline_d6 = d6,
  baseline_hsp_len_sum = hsp_len_sum,
  baseline_hsp_count_raw = hsp_count_raw,
  baseline_hsp_count_trimmed = hsp_count_trimmed
)]
if (!is.null(manifest_stratum_map)) {
  baseline_subset[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
  baseline_subset <- merge(baseline_subset, manifest_stratum_map, by = ".pair_key", all.x = TRUE)
  baseline_subset[is.na(stratum), stratum := "UNASSIGNED"]
}

comparison_rows <- list()
overview_rows <- list()
stratum_rows <- list()

for (profile_name in profile_names) {
  profile_table <- fread(file.path(profiles_dir, paste0(profile_name, ".tsv")))
  manifest_obj <- fromJSON(file.path(profiles_dir, paste0(profile_name, ".manifest.json")))

  merged_profile <- merge(
    baseline_subset,
    profile_table[, .(
      pair_id,
      d0,
      d4,
      d6,
      hsp_len_sum,
      ident_sum,
      hsp_count_raw,
      hsp_count_trimmed
    )],
    by = "pair_id"
  )
  merged_profile[, `:=`(
    parameter_setting = profile_name,
    delta_d0 = d0 - baseline_d0,
    delta_d4 = d4 - baseline_d4,
    delta_d6 = d6 - baseline_d6,
    abs_delta_d0 = abs(d0 - baseline_d0),
    abs_delta_d4 = abs(d4 - baseline_d4),
    abs_delta_d6 = abs(d6 - baseline_d6),
    delta_hsp_len_sum = hsp_len_sum - baseline_hsp_len_sum
  )]
  ordered_columns <- c(
    "parameter_setting", "pair_id", "query_label", "ref_label",
    if ("stratum" %in% names(merged_profile)) "stratum" else NULL,
    "baseline_d0", "d0", "delta_d0", "abs_delta_d0",
    "baseline_d4", "d4", "delta_d4", "abs_delta_d4",
    "baseline_d6", "d6", "delta_d6", "abs_delta_d6",
    "baseline_hsp_len_sum", "hsp_len_sum", "delta_hsp_len_sum",
    "hsp_count_raw", "hsp_count_trimmed", "ident_sum"
  )
  setcolorder(merged_profile, ordered_columns)
  comparison_rows[[profile_name]] <- merged_profile

  overview_rows[[profile_name]] <- data.table(
    parameter_setting = profile_name,
    pairs_evaluated = nrow(merged_profile),
    mean_abs_delta_d0 = mean(merged_profile$abs_delta_d0, na.rm = TRUE),
    max_abs_delta_d0 = max(merged_profile$abs_delta_d0, na.rm = TRUE),
    mean_delta_d4_signed = mean(merged_profile$delta_d4, na.rm = TRUE),
    mean_abs_delta_d4 = mean(merged_profile$abs_delta_d4, na.rm = TRUE),
    median_abs_delta_d4 = median(merged_profile$abs_delta_d4, na.rm = TRUE),
    max_abs_delta_d4 = max(merged_profile$abs_delta_d4, na.rm = TRUE),
    mean_abs_delta_d6 = mean(merged_profile$abs_delta_d6, na.rm = TRUE),
    max_abs_delta_d6 = max(merged_profile$abs_delta_d6, na.rm = TRUE),
    total_elapsed_ms = manifest_obj$summary$total_elapsed_ms,
    blastn_stream_ms_sum = manifest_obj$timings_ms$blastn_stream_ms_sum,
    hsp_trim_ms_sum = manifest_obj$timings_ms$hsp_trim_ms_sum
  )

  if ("stratum" %in% names(merged_profile)) {
    per_stratum <- merged_profile[, .(
      parameter_setting = profile_name,
      pairs_evaluated = .N,
      mean_baseline_d4 = mean(baseline_d4, na.rm = TRUE),
      mean_d4 = mean(d4, na.rm = TRUE),
      mean_delta_d4_signed = mean(delta_d4, na.rm = TRUE),
      mean_abs_delta_d4 = mean(abs_delta_d4, na.rm = TRUE),
      median_abs_delta_d4 = median(abs_delta_d4, na.rm = TRUE),
      max_abs_delta_d4 = max(abs_delta_d4, na.rm = TRUE),
      mean_abs_delta_d0 = mean(abs_delta_d0, na.rm = TRUE),
      mean_abs_delta_d6 = mean(abs_delta_d6, na.rm = TRUE)
    ), by = stratum]
    stratum_rows[[profile_name]] <- per_stratum
  }
}

full_comparison_table <- rbindlist(comparison_rows, use.names = TRUE)
overview_table <- rbindlist(overview_rows, use.names = TRUE)

fwrite(full_comparison_table, summary_tsv_path, sep = "\t")
fwrite(overview_table, overview_tsv_path, sep = "\t")

if (length(stratum_rows) > 0L) {
  stratum_table <- rbindlist(stratum_rows, use.names = TRUE)
  fwrite(stratum_table, stratum_tsv_path, sep = "\t")
  cat(sprintf("[sweep] Wrote per-stratum summary to %s\n", stratum_tsv_path))
}

cat(sprintf("[sweep] Wrote %d rows to %s\n", nrow(full_comparison_table), summary_tsv_path))
print(overview_table)
RSCRIPT
