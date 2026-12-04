#!/usr/bin/env bash
set -euo pipefail

# run_parameter_sensitivity_sweep.sh — Sweep GGDC/BLAST+ parameter dimensions across
# an input genome directory and quantify d0, d4, d6 deltas vs. baseline settings.

INPUT_GENOME_DIR=""
OUTPUT_DIR=""
WORKER_JOBS=10

while [[ $# -gt 0 ]]; do
  case "$1" in
    --inputs)
      INPUT_GENOME_DIR="$2"
      shift 2
      ;;
    --out-dir)
      OUTPUT_DIR="$2"
      shift 2
      ;;
    --jobs)
      WORKER_JOBS="$2"
      shift 2
      ;;
    *)
      echo "Unknown option: $1 (supported: --inputs <dir> --out-dir <dir> --jobs <N>)" >&2
      exit 1
      ;;
  esac
done

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
INPUT_GENOME_DIR="${INPUT_GENOME_DIR:-${REPO_ROOT}/01_data/bacterial_genomes}"
OUTPUT_DIR="${OUTPUT_DIR:-${REPO_ROOT}/04_results/pilot_bacterial_genomes}"
SWEEP_TMP_DIR="${OUTPUT_DIR}/sweep_runs"

mkdir -p "${OUTPUT_DIR}" "${SWEEP_TMP_DIR}"

DDDH_BIN="$(command -v dddh-core 2>/dev/null || echo "${REPO_ROOT}/02_scripts/core_rust/target/release/dddh-core")"
if [[ ! -x "${DDDH_BIN}" ]]; then
  echo "ERROR: dddh-core binary not found on PATH or at ${DDDH_BIN}" >&2
  exit 1
fi

run_sweep_profile() {
  local profile_name="$1"
  shift
  local profile_tsv="${SWEEP_TMP_DIR}/${profile_name}.tsv"
  local profile_manifest="${SWEEP_TMP_DIR}/${profile_name}.manifest.json"
  echo "[sweep] Running profile '${profile_name}'..."
  "${DDDH_BIN}" all-vs-all \
    --inputs "${INPUT_GENOME_DIR}" \
    --no-cache \
    --jobs "${WORKER_JOBS}" \
    --threads-per-blast 1 \
    --out "${profile_tsv}" \
    --manifest "${profile_manifest}" \
    "$@"
}

run_sweep_profile "baseline" \
  --word-size 11 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "word_size_38" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "dust_soft_20_64_1" \
  --word-size 11 --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "word_size_38_dust_soft" \
  --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric mean_span

run_sweep_profile "trim_btop_query_only" \
  --word-size 11 --dust no --soft-masking false --trim-mode btop_query_only --hsp-len-metric mean_span

run_sweep_profile "trim_interval_proportional" \
  --word-size 11 --dust no --soft-masking false --trim-mode interval_proportional --hsp-len-metric mean_span

run_sweep_profile "len_metric_query_span" \
  --word-size 11 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric query_span

run_sweep_profile "len_metric_aln_len" \
  --word-size 11 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len

Rscript - "${SWEEP_TMP_DIR}" "${OUTPUT_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

cli_args <- commandArgs(trailingOnly = TRUE)
sweep_dir <- cli_args[1]
output_dir <- cli_args[2]

profile_names <- c(
  "baseline",
  "word_size_38",
  "dust_soft_20_64_1",
  "word_size_38_dust_soft",
  "trim_btop_query_only",
  "trim_interval_proportional",
  "len_metric_query_span",
  "len_metric_aln_len"
)

baseline_table <- fread(file.path(sweep_dir, "baseline.tsv"))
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

comparison_rows <- list()
overview_rows <- list()

for (profile_name in profile_names) {
  profile_table <- fread(file.path(sweep_dir, paste0(profile_name, ".tsv")))
  manifest_obj <- fromJSON(file.path(sweep_dir, paste0(profile_name, ".manifest.json")))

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
  setcolorder(merged_profile, c(
    "parameter_setting", "pair_id", "query_label", "ref_label",
    "baseline_d0", "d0", "delta_d0", "abs_delta_d0",
    "baseline_d4", "d4", "delta_d4", "abs_delta_d4",
    "baseline_d6", "d6", "delta_d6", "abs_delta_d6",
    "baseline_hsp_len_sum", "hsp_len_sum", "delta_hsp_len_sum",
    "hsp_count_raw", "hsp_count_trimmed", "ident_sum"
  ))
  comparison_rows[[profile_name]] <- merged_profile

  overview_rows[[profile_name]] <- data.table(
    parameter_setting = profile_name,
    pairs_evaluated = nrow(merged_profile),
    mean_abs_delta_d0 = mean(merged_profile$abs_delta_d0),
    max_abs_delta_d0 = max(merged_profile$abs_delta_d0),
    mean_abs_delta_d4 = mean(merged_profile$abs_delta_d4),
    median_abs_delta_d4 = median(merged_profile$abs_delta_d4),
    max_abs_delta_d4 = max(merged_profile$abs_delta_d4),
    mean_abs_delta_d6 = mean(merged_profile$abs_delta_d6),
    max_abs_delta_d6 = max(merged_profile$abs_delta_d6),
    total_elapsed_ms = manifest_obj$summary$total_elapsed_ms,
    blastn_stream_ms_sum = manifest_obj$timings_ms$blastn_stream_ms_sum,
    hsp_trim_ms_sum = manifest_obj$timings_ms$hsp_trim_ms_sum
  )
}

full_comparison_table <- rbindlist(comparison_rows, use.names = TRUE)
overview_table <- rbindlist(overview_rows, use.names = TRUE)

summary_tsv_path <- file.path(output_dir, "parameter_sensitivity_summary.tsv")
overview_tsv_path <- file.path(output_dir, "parameter_sensitivity_overview.tsv")
fwrite(full_comparison_table, summary_tsv_path, sep = "\t")
fwrite(overview_table, overview_tsv_path, sep = "\t")

cat(sprintf("[sweep] Wrote %d rows to %s\n", nrow(full_comparison_table), summary_tsv_path))
print(overview_table)
RSCRIPT
