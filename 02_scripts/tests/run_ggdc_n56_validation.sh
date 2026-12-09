#!/usr/bin/env bash
set -euo pipefail

# run_ggdc_n56_validation.sh — Execute full n=56 Stage A fast parameter sweep
# (--ani --bootstrap 100 --no-cache) on milestone2_n56_manifest.tsv, refresh
# milestone2_n56_ggdc_filled.tsv with local reference metrics, and evaluate
# profiles against GGDC 3.0 via evaluate_sweep_against_ggdc.R.

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
MANIFEST_TSV="${REPO_ROOT}/01_data/ggdc_benchmark/milestone2_n56_manifest.tsv"
GGDC_CSV_DIR="${REPO_ROOT}/04_results/ggdc_results"
GGDC_FILLED_TSV="${REPO_ROOT}/01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv"
OUT_DIR="${REPO_ROOT}/04_results/ggdc_n56_validation"
WORKER_JOBS=18

while [[ $# -gt 0 ]]; do
  case "$1" in
    --manifest-in)
      MANIFEST_TSV="$2"
      shift 2
      ;;
    --ggdc-csv-dir)
      GGDC_CSV_DIR="$2"
      shift 2
      ;;
    --ggdc-filled-tsv)
      GGDC_FILLED_TSV="$2"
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

DDDH_CORE_BIN="$(command -v dddh-core 2>/dev/null || echo "${REPO_ROOT}/02_scripts/core_rust/target/release/dddh-core")"
if [[ ! -x "${DDDH_CORE_BIN}" ]]; then
  echo "ERROR: dddh-core binary not found." >&2
  exit 1
fi
if [[ ! -f "${MANIFEST_TSV}" ]]; then
  echo "ERROR: Missing manifest TSV: ${MANIFEST_TSV}" >&2
  exit 1
fi

PROFILES_DIR="${OUT_DIR}/profiles"
EVAL_DIR="${OUT_DIR}/sweep_eval"
mkdir -p "${PROFILES_DIR}" "${EVAL_DIR}"

run_validation_profile() {
  local profile_name="$1"
  shift
  echo "[n56_val] Running profile '${profile_name}'..."
  "${DDDH_CORE_BIN}" batch \
    --manifest-in "${MANIFEST_TSV}" \
    --ani \
    --bootstrap 100 \
    --no-cache \
    --jobs "${WORKER_JOBS}" \
    --threads-per-blast 1 \
    --out "${PROFILES_DIR}/${profile_name}.tsv" \
    --manifest "${PROFILES_DIR}/${profile_name}.manifest.json" \
    "$@"
}

run_validation_profile "w38_btop_exact_aln_len_dust_no" \
  --engine blastn --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len

run_validation_profile "w38_btop_exact_aln_len_dust_soft" \
  --engine blastn --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_exact --hsp-len-metric aln_len

run_validation_profile "w38_btop_query_only_aln_len_dust_no" \
  --engine blastn --word-size 38 --dust no --soft-masking false --trim-mode btop_query_only --hsp-len-metric aln_len

run_validation_profile "w38_btop_query_only_mean_dust_soft" \
  --engine blastn --word-size 38 --dust "20 64 1" --soft-masking true --trim-mode btop_query_only --hsp-len-metric mean_span

run_validation_profile "w38_btop_exact_mean_dust_no" \
  --engine blastn --word-size 38 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric mean_span

run_validation_profile "w28_btop_exact_aln_len_dust_no" \
  --engine blastn --word-size 28 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len

run_validation_profile "w46_btop_exact_aln_len_dust_no" \
  --engine blastn --word-size 46 --dust no --soft-masking false --trim-mode btop_exact --hsp-len-metric aln_len

run_validation_profile "engine_nucmer" \
  --engine nucmer --trim-mode interval_proportional --hsp-len-metric mean_span

echo "[n56_val] Refreshing ${GGDC_FILLED_TSV} with w38_btop_query_only_aln_len_dust_no metrics..."
Rscript "${REPO_ROOT}/02_scripts/R/ingest_ggdc_results.R" \
  --ggdc-csv-dir "${GGDC_CSV_DIR}" \
  --manifest-in "${MANIFEST_TSV}" \
  --local-tsv "${PROFILES_DIR}/w38_btop_query_only_aln_len_dust_no.tsv" \
  --out-tsv "${GGDC_FILLED_TSV}" \
  --report-json "${OUT_DIR}/n56_ingest_report.json" \
  --require-complete

echo "[n56_val] Evaluating Stage A/B leaderboard across all profiles..."
Rscript "${REPO_ROOT}/02_scripts/R/evaluate_sweep_against_ggdc.R" \
  --ggdc-filled-tsv "${GGDC_FILLED_TSV}" \
  --profiles-dir "${PROFILES_DIR}" \
  --out-dir "${EVAL_DIR}" \
  --cv-mode loo \
  --transform log \
  --baseline-profile "w38_btop_query_only_aln_len_dust_no"

echo "[n56_val] Fitting local validation model + generating Stage A/B/C reports..."
Rscript "${REPO_ROOT}/02_scripts/R/calibrate_dddh.R" \
  --mode fit \
  --transform log \
  --calibration-label "GGDC3_VALIDATED_N56" \
  --local-tsv "${PROFILES_DIR}/w38_btop_query_only_aln_len_dust_no.tsv" \
  --benchmark-tsv "${GGDC_FILLED_TSV}" \
  --manifest-json "${PROFILES_DIR}/w38_btop_query_only_aln_len_dust_no.manifest.json" \
  --model-rds "${OUT_DIR}/ggdc3_calibrated_n56_local.rds" \
  --out-json "${OUT_DIR}/ggdc3_calibrated_n56_local.json" \
  --emit-loocv-tsv "${OUT_DIR}/w38_btop_query_only_aln_len_dust_no_loocv_calibrated.tsv" \
  --boot-reps 200

Rscript "${REPO_ROOT}/02_scripts/R/calibrate_dddh.R" \
  --mode predict \
  --local-tsv "${PROFILES_DIR}/w38_btop_query_only_aln_len_dust_no.tsv" \
  --model-rds "${OUT_DIR}/ggdc3_calibrated_n56_local.rds" \
  --out-tsv "${OUT_DIR}/w38_btop_query_only_aln_len_dust_no_calibrated.tsv"

Rscript "${REPO_ROOT}/02_scripts/R/validate_benchmark.R" \
  --local-tsv "${OUT_DIR}/w38_btop_query_only_aln_len_dust_no_calibrated.tsv" \
  --benchmark-tsv "${GGDC_FILLED_TSV}" \
  --out-dir "${OUT_DIR}/validation_report_btop_query_only_insample"

Rscript "${REPO_ROOT}/02_scripts/R/validate_benchmark.R" \
  --local-tsv "${OUT_DIR}/w38_btop_query_only_aln_len_dust_no_loocv_calibrated.tsv" \
  --benchmark-tsv "${GGDC_FILLED_TSV}" \
  --out-dir "${OUT_DIR}/validation_report_btop_query_only_loocv"
