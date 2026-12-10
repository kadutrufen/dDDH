#!/usr/bin/env bash
set -euo pipefail

# test_metacentrum_pbs.sh — End-to-end Nextflow verification script for MetaCentrum PBS Pro
# (-profile pbs_metacentrum with per-node $SCRATCHDIR BLAST/skani caching) or local smoke check.

RUN_PROFILE="pbs_metacentrum"
OUT_DIR="04_results/metacentrum_pbs_smoke"
BATCH_SIZE=2
KEEP_WORK_DIR=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --profile)
      if [[ $# -lt 2 ]]; then
        echo "ERROR: --profile requires 'pbs_metacentrum' or 'local'" >&2
        exit 1
      fi
      RUN_PROFILE="$2"
      shift 2
      ;;
    --outdir)
      if [[ $# -lt 2 ]]; then
        echo "ERROR: --outdir requires a directory path" >&2
        exit 1
      fi
      OUT_DIR="$2"
      shift 2
      ;;
    --batch-size)
      if [[ $# -lt 2 ]]; then
        echo "ERROR: --batch-size requires an integer" >&2
        exit 1
      fi
      BATCH_SIZE="$2"
      shift 2
      ;;
    --keep-work)
      KEEP_WORK_DIR=1
      shift
      ;;
    -h|--help)
      echo "Usage: bash 05_admin/test_metacentrum_pbs.sh [--profile pbs_metacentrum|local] [--outdir 04_results/metacentrum_pbs_smoke] [--batch-size 2] [--keep-work]"
      exit 0
      ;;
    *)
      echo "ERROR: Unknown argument '$1'" >&2
      exit 1
      ;;
  esac
done

case "${RUN_PROFILE}" in
  pbs_metacentrum|local)
    ;;
  *)
    echo "ERROR: Invalid --profile '${RUN_PROFILE}'. Expected 'pbs_metacentrum' or 'local'." >&2
    exit 1
    ;;
esac

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
case "${OUT_DIR}" in
  /*)
    RESOLVED_OUT_DIR="${OUT_DIR}"
    ;;
  *)
    RESOLVED_OUT_DIR="${REPO_ROOT}/${OUT_DIR}"
    ;;
esac

# Load optional MetaCentrum software modules when running on cluster frontends
if command -v module >/dev/null 2>&1 || type module >/dev/null 2>&1; then
  module add conda-modules >/dev/null 2>&1 || true
  module add mambaforge >/dev/null 2>&1 || true
fi

if ! command -v dddh-core >/dev/null 2>&1 || ! command -v nextflow >/dev/null 2>&1; then
  ENV_PREFIX_FOUND=""
  for conda_cmd in mamba conda micromamba; do
    if command -v "${conda_cmd}" >/dev/null 2>&1; then
      ENV_PREFIX_FOUND="$("${conda_cmd}" info --envs 2>/dev/null | awk '$1 == "dddh" { print $NF; exit }')"
      if [[ -z "${ENV_PREFIX_FOUND}" ]]; then
        ENV_PREFIX_FOUND="$("${conda_cmd}" info --envs 2>/dev/null | awk '/\/envs\/dddh$/ { print $NF; exit }')"
      fi
      if [[ -n "${ENV_PREFIX_FOUND}" ]]; then
        break
      fi
    fi
  done
  if [[ -n "${ENV_PREFIX_FOUND}" && -d "${ENV_PREFIX_FOUND}/bin" ]]; then
    export PATH="${ENV_PREFIX_FOUND}/bin:${PATH}"
  fi
fi

echo "=== [1/4] Verifying dddh / Nextflow runtime environment ==="
MISSING_TOOLS=()
for required_cmd in dddh dddh-core blastn makeblastdb skani Rscript nextflow; do
  if command -v "${required_cmd}" >/dev/null 2>&1; then
    printf "      %-14s %s\n" "${required_cmd}:" "$(command -v "${required_cmd}")"
  else
    MISSING_TOOLS+=("${required_cmd}")
  fi
done
if [[ "${#MISSING_TOOLS[@]}" -gt 0 ]]; then
  echo "ERROR: Missing required executable(s) on PATH: ${MISSING_TOOLS[*]}" >&2
  echo "Activate the 'dddh' environment (or run 05_admin/setup_metacentrum.sh first)." >&2
  exit 1
fi

if [[ "${RUN_PROFILE}" == "pbs_metacentrum" ]] && ! command -v qsub >/dev/null 2>&1; then
  echo "WARNING: 'qsub' (PBS Pro) is not available on this host." >&2
  echo "Run this script on a MetaCentrum frontend (e.g. skirit/tarkil), or pass --profile local for workstation smoke testing." >&2
  exit 1
fi

SYNTHETIC_DIR="${RESOLVED_OUT_DIR}/synthetic_genomes"
GUARDRAIL_DIR="${RESOLVED_OUT_DIR}/guardrail_genomes"
RESULTS_DIR="${RESOLVED_OUT_DIR}/results"
WORK_DIR="${RESOLVED_OUT_DIR}/work"
CACHE_DIR="${RESOLVED_OUT_DIR}/nf_cache"
SQLITE_PATH="${RESOLVED_OUT_DIR}/pair_cache.sqlite"
TRACE_PATH="${RESOLVED_OUT_DIR}/nextflow_trace.tsv"
PAIRS_MANIFEST="${RESOLVED_OUT_DIR}/pairs_manifest.tsv"

rm -rf "${RESOLVED_OUT_DIR}"
mkdir -p "${SYNTHETIC_DIR}" "${GUARDRAIL_DIR}" "${RESULTS_DIR}" "${WORK_DIR}" "${CACHE_DIR}"

echo "=== [2/4] Generating 4-genome synthetic manifest (6 pairwise comparisons) ==="
Rscript "${REPO_ROOT}/02_scripts/tests/generate_synthetic.R" \
  --out-dir "${SYNTHETIC_DIR}" \
  --guardrail-out-dir "${GUARDRAIL_DIR}"

SYNTHETIC_FASTAS=(
  "synthetic_genomes/synthetic_reference_genome.fna"
  "synthetic_genomes/synthetic_reference_reordered.fna"
  "synthetic_genomes/synthetic_95pct_extra_repeats.fna"
  "synthetic_genomes/synthetic_72pct_partial_gc_shift.fna"
)

printf "fasta_a\tfasta_b\n" > "${PAIRS_MANIFEST}"
for first_idx in 0 1 2; do
  next_start="$((first_idx + 1))"
  for second_idx in $(seq "${next_start}" 3); do
    printf "%s\t%s\n" "${SYNTHETIC_FASTAS[${first_idx}]}" "${SYNTHETIC_FASTAS[${second_idx}]}" >> "${PAIRS_MANIFEST}"
  done
done

echo "=== [3/4] Running Nextflow pipeline (-profile ${RUN_PROFILE}, --use_scratch_cache true, --preset ggdc3, --calibrate true) ==="
WALL_START_SEC="$(date +%s)"
(
  cd "${RESOLVED_OUT_DIR}"
  if [[ "${RUN_PROFILE}" == "local" && -z "${SCRATCHDIR:-}" ]]; then
    export SCRATCHDIR="${RESOLVED_OUT_DIR}/scratch_cache"
    mkdir -p "${SCRATCHDIR}"
  fi
  nextflow -log "${RESOLVED_OUT_DIR}/nextflow.log" run "${REPO_ROOT}/02_scripts/workflows/dddh_pipeline.nf" \
    -c "${REPO_ROOT}/02_scripts/workflows/nextflow.config" \
    -profile "${RUN_PROFILE}" \
    -work-dir "${WORK_DIR}" \
    -with-trace "${TRACE_PATH}" \
    --pairs_manifest "${PAIRS_MANIFEST}" \
    --batch_size "${BATCH_SIZE}" \
    --max_concurrent_batches 4 \
    --threads_per_blast 1 \
    --use_scratch_cache true \
    --preset ggdc3 \
    --ani true \
    --bootstrap 100 \
    --calibrate true \
    --build_tree true \
    --cache_dir "${CACHE_DIR}" \
    --outdir "${RESULTS_DIR}" \
    --sqlite_path "${SQLITE_PATH}" \
    --dddh_bin "$(command -v dddh-core)" \
    --r_scripts_dir "${REPO_ROOT}/02_scripts/R"
)
WALL_END_SEC="$(date +%s)"
TOTAL_WALL_SEC="$((WALL_END_SEC - WALL_START_SEC))"

echo "=== [4/4] Verifying PBS/local Nextflow trace and calibrated workflow outputs ==="
Rscript - "${TRACE_PATH}" "${RESULTS_DIR}" "${SQLITE_PATH}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
})

cli_args <- commandArgs(trailingOnly = TRUE)
trace_path <- cli_args[1]
results_dir <- cli_args[2]
sqlite_path <- cli_args[3]

if (!file.exists(trace_path)) stop("Missing Nextflow trace: ", trace_path)
trace_table <- fread(trace_path)
stopifnot(nrow(trace_table) >= 5L, all(trace_table$status == "COMPLETED"))

cat("Nextflow Trace Summary (tasks, native/PBS job IDs, status, wall, RSS):\n")
display_columns <- intersect(c("task_id", "native_id", "name", "status", "realtime", "peak_rss"), names(trace_table))
print(trace_table[, ..display_columns])

raw_tsv_path <- file.path(results_dir, "all_pairs.tsv")
calibrated_tsv_path <- file.path(results_dir, "all_pairs_calibrated.tsv")
tree_nwk_path <- file.path(results_dir, "fastme_tree.nwk")
d4_matrix_path <- file.path(results_dir, "d4_matrix.tsv")
d4_clusters_path <- file.path(results_dir, "d4_clusters.tsv")

for (required_file in c(raw_tsv_path, calibrated_tsv_path, tree_nwk_path, d4_matrix_path, d4_clusters_path, sqlite_path)) {
  if (!file.exists(required_file) || file.info(required_file)$size <= 0) {
    stop("Missing or empty workflow output artifact: ", required_file)
  }
}

raw_results_table <- fread(raw_tsv_path)
calibrated_results_table <- fread(calibrated_tsv_path)
stopifnot(
  nrow(raw_results_table) == 6L,
  nrow(calibrated_results_table) == 6L,
  all(calibrated_results_table$status == "OK"),
  all(is.finite(calibrated_results_table$dddh_f2_pct)),
  all(calibrated_results_table$calibration_status == "GGDC3_VALIDATED_N56")
)

sqlite_connection <- dbConnect(SQLite(), sqlite_path)
pair_count <- dbGetQuery(sqlite_connection, "SELECT COUNT(*) AS n_rows FROM pair_distances")$n_rows[1L]
dbDisconnect(sqlite_connection)
if (pair_count < 1L) stop("SQLite cache table is empty after Nextflow aggregation")

message(sprintf(
  "[test_metacentrum_pbs.sh] Verified %d pairs calibrated (GGDC3_VALIDATED_N56), FastME tree, and SQLite cache (%d rows)",
  nrow(calibrated_results_table), pair_count
))
RSCRIPT

if [[ "${KEEP_WORK_DIR}" -eq 0 ]]; then
  rm -rf "${WORK_DIR}" "${RESOLVED_OUT_DIR}/.nextflow"
fi

echo "=== METACENTRUM NEXTFLOW VERIFICATION SUCCEEDED in ${TOTAL_WALL_SEC}s ==="
echo "Outputs: ${RESULTS_DIR} | Trace: ${TRACE_PATH}"
