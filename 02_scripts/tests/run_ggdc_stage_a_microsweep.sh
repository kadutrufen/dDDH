#!/usr/bin/env bash
set -euo pipefail

# run_ggdc_stage_a_microsweep.sh — Run a targeted Stage A micro-sweep of word_size=38
# trim/length/dust/reward settings strictly on the matched real GGDC 3.0 benchmark pairs,
# merge existing reference profiles (w11/w28/w38/w46/nucmer), and emit detailed
# Stage A accuracy leaderboards + per-pair residual tables.

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
GGDC_FILLED_TSV="${REPO_ROOT}/01_data/ggdc_benchmark/pilot_8pairs_ggdc_filled.tsv"
EXISTING_PROFILES_DIR="${REPO_ROOT}/04_results/benchmark_selection/sweep_profiles"
OUT_DIR="${REPO_ROOT}/04_results/ggdc_pilot_eval"
WORKER_JOBS=8

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ggdc-filled-tsv)
      GGDC_FILLED_TSV="$2"
      shift 2
      ;;
    --existing-profiles-dir)
      EXISTING_PROFILES_DIR="$2"
      shift 2
      ;;
    --out-dir)
      OUT_DIR="$2"
      shift 2
      ;;
    --jobs)
      WORKER_JOBS="$2"
      shift 2
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

if [[ ! -f "${GGDC_FILLED_TSV}" ]]; then
  echo "ERROR: --ggdc-filled-tsv not found: ${GGDC_FILLED_TSV}" >&2
  exit 1
fi

DDDH_CORE_BIN="$(command -v dddh-core 2>/dev/null || echo "${REPO_ROOT}/02_scripts/core_rust/target/release/dddh-core")"
if [[ ! -x "${DDDH_CORE_BIN}" ]]; then
  echo "ERROR: dddh-core binary not found." >&2
  exit 1
fi

PROFILES_OUT_DIR="${OUT_DIR}/profiles"
MICRO_MANIFEST="${OUT_DIR}/pilot_matched_manifest.tsv"
rm -rf "${PROFILES_OUT_DIR}"
mkdir -p "${PROFILES_OUT_DIR}"

echo "[microsweep] Extracting matched pair manifest from ${GGDC_FILLED_TSV}..."
Rscript - "${GGDC_FILLED_TSV}" "${MICRO_MANIFEST}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
})
cli_args <- commandArgs(trailingOnly = TRUE)
filled_table <- fread(cli_args[1])
matched_rows <- filled_table[is.finite(ggdc_d4) & is.finite(ggdc_d0) & is.finite(ggdc_d6)]
if (nrow(matched_rows) == 0L) {
  stop("No finite GGDC pairs found in --ggdc-filled-tsv.")
}
manifest_out <- matched_rows[, .(fasta_a = query_fasta, fasta_b = ref_fasta)]
fwrite(manifest_out, cli_args[2], sep = "\t", quote = FALSE)
cat(sprintf("[microsweep] Prepared %d-pair manifest -> %s\n", nrow(manifest_out), cli_args[2]))
RSCRIPT

run_micro_profile() {
  local profile_name="$1"
  shift
  echo "[microsweep] Running ${profile_name}..."
  "${DDDH_CORE_BIN}" batch \
    --manifest-in "${MICRO_MANIFEST}" \
    --no-cache \
    --jobs "${WORKER_JOBS}" \
    --threads-per-blast 1 \
    --out "${PROFILES_OUT_DIR}/${profile_name}.tsv" \
    --manifest "${PROFILES_OUT_DIR}/${profile_name}.manifest.json" \
    "$@"
}

run_micro_profile "w38_btop_exact_mean_dust_no" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_micro_profile "w38_btop_exact_mean_dust_soft" \
  --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric mean_span

run_micro_profile "w38_btop_query_only_mean_dust_no" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_query_only --hsp-len-metric mean_span

run_micro_profile "w38_btop_query_only_mean_dust_soft" \
  --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_query_only --hsp-len-metric mean_span

run_micro_profile "w38_btop_exact_aln_len_dust_no" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len

run_micro_profile "w38_btop_exact_aln_len_dust_soft" \
  --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric aln_len

run_micro_profile "w38_btop_query_only_aln_len_dust_no" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_query_only --hsp-len-metric aln_len

run_micro_profile "w38_btop_query_only_aln_len_dust_soft" \
  --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_query_only --hsp-len-metric aln_len

run_micro_profile "w38_interval_prop_mean_dust_no" \
  --word-size 38 --dust no --soft-masking false --trim-mode interval_proportional --hsp-len-metric mean_span

run_micro_profile "w38_legacy_rew1_pen3_aln_len" \
  --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len \
  --blast-arg -reward --blast-arg 1 --blast-arg -penalty --blast-arg -3 \
  --blast-arg -gapopen --blast-arg 5 --blast-arg -gapextend --blast-arg 2

echo "[microsweep] Scoring all micro-sweep and existing sweep profiles against real GGDC 3.0 metrics..."
Rscript - "${GGDC_FILLED_TSV}" "${PROFILES_OUT_DIR}" "${EXISTING_PROFILES_DIR}" "${OUT_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

cli_args <- commandArgs(trailingOnly = TRUE)
ggdc_filled_tsv <- cli_args[1]
micro_profiles_dir <- cli_args[2]
existing_profiles_dir <- cli_args[3]
out_dir <- cli_args[4]

strip_fasta_extension <- function(input_paths) {
  base_names <- basename(trimws(as.character(input_paths)))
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

ggdc_table <- fread(ggdc_filled_tsv)
ggdc_table <- ggdc_table[is.finite(ggdc_d4) & is.finite(ggdc_d0) & is.finite(ggdc_d6)]
ggdc_table[, .pair_key := build_canonical_pair_key(query_fasta, ref_fasta)]

reference_profile_specs <- list(
  list(source_name = "baseline", alias_name = "ref_baseline_w11"),
  list(source_name = "word_size_28", alias_name = "ref_word_size_28"),
  list(source_name = "word_size_38", alias_name = "ref_word_size_38"),
  list(source_name = "word_size_46", alias_name = "ref_word_size_46"),
  list(source_name = "engine_nucmer", alias_name = "ref_engine_nucmer")
)

profile_sources <- list()
for (micro_tsv in sort(list.files(micro_profiles_dir, pattern = "\\.tsv$", full.names = TRUE))) {
  profile_name <- sub("\\.tsv$", "", basename(micro_tsv))
  profile_sources[[profile_name]] <- list(
    tsv_path = micro_tsv,
    manifest_path = file.path(micro_profiles_dir, paste0(profile_name, ".manifest.json"))
  )
}
if (nzchar(existing_profiles_dir) && dir.exists(existing_profiles_dir)) {
  for (ref_spec in reference_profile_specs) {
    src_tsv <- file.path(existing_profiles_dir, paste0(ref_spec$source_name, ".tsv"))
    src_manifest <- file.path(existing_profiles_dir, paste0(ref_spec$source_name, ".manifest.json"))
    if (file.exists(src_tsv)) {
      profile_sources[[ref_spec$alias_name]] <- list(
        tsv_path = src_tsv,
        manifest_path = src_manifest
      )
    }
  }
}

compute_stage_a_stats <- function(observed_vals, predicted_vals) {
  errors_vec <- predicted_vals - observed_vals
  list(
    pearson_r = suppressWarnings(stats::cor(observed_vals, predicted_vals, method = "pearson")),
    mae = mean(abs(errors_vec)),
    rmse = sqrt(mean(errors_vec^2)),
    bias = mean(errors_vec),
    max_abs_err = max(abs(errors_vec))
  )
}

leaderboard_list <- list()
residuals_list <- list()

for (profile_name in names(profile_sources)) {
  source_info <- profile_sources[[profile_name]]
  profile_table <- fread(source_info$tsv_path)
  profile_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
  joined_rows <- merge(
    ggdc_table[, .(
      .pair_key, pair_label, stratum, ggdc_d0, ggdc_d4, ggdc_d6, ggdc_dddh_f2, ggdc_prob70_f2, ggdc_delta_gc
    )],
    profile_table[, .(
      .pair_key, d0, d4, d6, delta_gc, hsp_len_sum, ident_sum, mean_cov, engine, trim_mode, elapsed_ms
    )],
    by = ".pair_key"
  )
  if (nrow(joined_rows) == 0L) next

  d4_metrics <- compute_stage_a_stats(joined_rows$ggdc_d4, joined_rows$d4)
  d0_metrics <- compute_stage_a_stats(joined_rows$ggdc_d0, joined_rows$d0)
  d6_metrics <- compute_stage_a_stats(joined_rows$ggdc_d6, joined_rows$d6)

  wall_ms <- NA_real_
  align_ms <- NA_real_
  word_size_val <- NA_character_
  if (file.exists(source_info$manifest_path)) {
    manifest_obj <- fromJSON(source_info$manifest_path)
    wall_ms <- as.numeric(manifest_obj$summary$total_elapsed_ms)
    align_ms <- as.numeric(manifest_obj$timings_ms$blastn_stream_ms_sum)
    word_size_val <- if (!is.null(manifest_obj$parameters$word_size)) as.character(manifest_obj$parameters$word_size) else "default"
  }

  leaderboard_list[[profile_name]] <- data.table(
    profile_name = profile_name,
    engine = joined_rows$engine[1L],
    word_size = word_size_val,
    trim_mode = joined_rows$trim_mode[1L],
    n_pairs = nrow(joined_rows),
    d4_pearson_r = round(d4_metrics$pearson_r, 6),
    d4_mae = round(d4_metrics$mae, 6),
    d4_rmse = round(d4_metrics$rmse, 6),
    d4_bias = round(d4_metrics$bias, 6),
    d4_max_abs_err = round(d4_metrics$max_abs_err, 6),
    d0_pearson_r = round(d0_metrics$pearson_r, 6),
    d0_mae = round(d0_metrics$mae, 6),
    d0_rmse = round(d0_metrics$rmse, 6),
    d0_bias = round(d0_metrics$bias, 6),
    d6_pearson_r = round(d6_metrics$pearson_r, 6),
    d6_mae = round(d6_metrics$mae, 6),
    d6_rmse = round(d6_metrics$rmse, 6),
    d6_bias = round(d6_metrics$bias, 6),
    manifest_wall_ms = wall_ms,
    manifest_align_ms_sum = align_ms
  )

  joined_rows[, `:=`(
    profile_name = profile_name,
    err_d0 = d0 - ggdc_d0,
    err_d4 = d4 - ggdc_d4,
    err_d6 = d6 - ggdc_d6
  )]
  residuals_list[[profile_name]] <- joined_rows[, .(
    profile_name, pair_label, stratum,
    ggdc_d0, d0, err_d0,
    ggdc_d4, d4, err_d4,
    ggdc_d6, d6, err_d6,
    ggdc_delta_gc, delta_gc, mean_cov
  )]
}

leaderboard_table <- rbindlist(leaderboard_list, use.names = TRUE)
setorder(leaderboard_table, d4_mae, d0_mae, d6_mae)
residuals_table <- rbindlist(residuals_list, use.names = TRUE)

leaderboard_tsv <- file.path(out_dir, "stage_a_8pairs_leaderboard.tsv")
residuals_tsv <- file.path(out_dir, "stage_a_8pairs_residuals.tsv")
fwrite(leaderboard_table, leaderboard_tsv, sep = "\t", quote = FALSE)
fwrite(residuals_table, residuals_tsv, sep = "\t", quote = FALSE)

cat(sprintf("[microsweep] Wrote Stage A leaderboard -> %s\n", leaderboard_tsv))
print(leaderboard_table[, .(
  profile_name, d4_pearson_r, d4_mae, d4_bias, d4_max_abs_err, d0_mae, d0_bias, d6_mae, d6_bias
)])
RSCRIPT