#!/usr/bin/env bash
set -euo pipefail

STRICT_ENV=0
for cli_arg in "$@"; do
  case "${cli_arg}" in
    --strict-env) STRICT_ENV=1 ;;
    *)
      echo "Unknown option: ${cli_arg} (supported: --strict-env)" >&2
      exit 1
      ;;
  esac
done

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
RUST_DIR="${REPO_ROOT}/02_scripts/core_rust"
SYNTHETIC_DIR="${REPO_ROOT}/01_data/synthetic"
OUTPUT_DIR="${REPO_ROOT}/04_results/smoke_test"

if [[ "${STRICT_ENV}" -eq 1 ]]; then
  echo "[1/12] Strict environment mode enabled (no external conda/mamba fallback paths)"
  unset BLASTN_BIN MAKEBLASTDB_BIN NUCMER_BIN SKANI_BIN || true
  for required_command in dddh dddh-core blastn makeblastdb nucmer skani Rscript sqlite3 nextflow java; do
    if ! command -v "${required_command}" >/dev/null 2>&1; then
      echo "FAIL (--strict-env): '${required_command}' not found on active PATH" >&2
      exit 1
    fi
  done
  DDDH_BIN="$(command -v dddh-core)"
  DDDH_WRAPPER_BIN="$(command -v dddh)"
  if [[ -n "${CONDA_PREFIX:-}" ]]; then
    for required_command in dddh dddh-core blastn makeblastdb nucmer skani; do
      resolved_binary="$(command -v "${required_command}")"
      if [[ "${resolved_binary}" != "${CONDA_PREFIX}/bin/${required_command}" ]]; then
        echo "FAIL (--strict-env): '${required_command}' resolved to '${resolved_binary}' instead of '${CONDA_PREFIX}/bin/${required_command}'" >&2
        exit 1
      fi
    done
  fi
  echo "      CONDA_PREFIX: ${CONDA_PREFIX:-unset}"
  echo "      dddh:         ${DDDH_WRAPPER_BIN}"
  echo "      dddh-core:    ${DDDH_BIN}"
  echo "      blastn:       $(command -v blastn)"
  echo "      nucmer:       $(command -v nucmer)"
  echo "      skani:        $(command -v skani)"
  echo "      nextflow:     $(command -v nextflow)"
else
  if ! command -v cargo >/dev/null 2>&1 && [[ -x "${HOME}/.cargo/bin/cargo" ]]; then
    export PATH="${HOME}/.cargo/bin:${PATH}"
  fi
  resolve_binary_path() {
    local tool_name="$1"
    local discovered_path=""
    if command -v "${tool_name}" >/dev/null 2>&1; then
      command -v "${tool_name}"
      return 0
    fi
    for env_root in "${HOME}/miniforge3/envs" "${HOME}/.local/share/mamba/envs" "${HOME}/mambaforge/envs" "${HOME}/miniconda3/envs"; do
      if [[ -d "${env_root}" ]]; then
        discovered_path="$(find "${env_root}" -maxdepth 3 -type f -name "${tool_name}" 2>/dev/null | head -n 1 || true)"
        if [[ -n "${discovered_path}" && -x "${discovered_path}" ]]; then
          echo "${discovered_path}"
          return 0
        fi
      fi
    done
    return 1
  }
  export BLASTN_BIN="${BLASTN_BIN:-$(resolve_binary_path blastn)}"
  export MAKEBLASTDB_BIN="${MAKEBLASTDB_BIN:-$(resolve_binary_path makeblastdb)}"
  export NUCMER_BIN="${NUCMER_BIN:-$(resolve_binary_path nucmer)}"
  export SKANI_BIN="${SKANI_BIN:-$(resolve_binary_path skani)}"
  DDDH_BIN="${RUST_DIR}/target/release/dddh-core"
  DDDH_WRAPPER_BIN="${REPO_ROOT}/02_scripts/cli/dddh"
  echo "[1/12] Resolved binaries:"
  echo "      dddh:        ${DDDH_WRAPPER_BIN}"
  echo "      blastn:      ${BLASTN_BIN}"
  echo "      makeblastdb: ${MAKEBLASTDB_BIN}"
  echo "      nucmer:      ${NUCMER_BIN}"
  echo "      skani:       ${SKANI_BIN}"
fi

echo "[2/12] Running Rust unit tests..."
if command -v cargo >/dev/null 2>&1 || [[ -x "${HOME}/.cargo/bin/cargo" ]]; then
  CARGO_BIN="$(command -v cargo 2>/dev/null || echo "${HOME}/.cargo/bin/cargo")"
  (cd "${RUST_DIR}" && "${CARGO_BIN}" test --release)
  if [[ "${STRICT_ENV}" -eq 0 ]]; then
    (cd "${RUST_DIR}" && "${CARGO_BIN}" build --release)
  fi
else
  echo "      Skipping cargo test (cargo unavailable in runtime-only environment); testing ${DDDH_BIN}"
fi

rm -rf "${OUTPUT_DIR}"
mkdir -p "${OUTPUT_DIR}"
GUARDRAIL_DIR="${OUTPUT_DIR}/guardrail_inputs"

echo "[3/12] Generating deterministic synthetic test genomes..."
rm -f "${SYNTHETIC_DIR}"/syn_*.fna
Rscript "${REPO_ROOT}/02_scripts/tests/generate_synthetic.R" \
  --out-dir "${SYNTHETIC_DIR}" \
  --guardrail-out-dir "${GUARDRAIL_DIR}"
cp "${SYNTHETIC_DIR}/synthetic_reference_genome.fna" "${GUARDRAIL_DIR}/"
cp "${SYNTHETIC_DIR}/synthetic_95pct_extra_repeats.fna" "${GUARDRAIL_DIR}/"
cp "${SYNTHETIC_DIR}/synthetic_72pct_partial_gc_shift.fna" "${GUARDRAIL_DIR}/"

FASTA_REFERENCE="${SYNTHETIC_DIR}/synthetic_reference_genome.fna"
FASTA_REORDERED="${SYNTHETIC_DIR}/synthetic_reference_reordered.fna"
FASTA_REPEATS="${SYNTHETIC_DIR}/synthetic_95pct_extra_repeats.fna"
FASTA_DIVERGED="${SYNTHETIC_DIR}/synthetic_72pct_partial_gc_shift.fna"

echo "[4/12] Running Milestone 1 pairwise invariants (--no-cache fresh alignments)..."
"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REFERENCE}" --no-cache \
  --out "${OUTPUT_DIR}/pair_reference_self.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_reference_self.json"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REORDERED}" --no-cache \
  --out "${OUTPUT_DIR}/pair_reference_vs_reordered.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" --no-cache \
  --out "${OUTPUT_DIR}/pair_reference_vs_repeats.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_reference_vs_repeats.json"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" \
  --trim-mode btop_query_only --no-cache \
  --out "${OUTPUT_DIR}/pair_reference_vs_repeats_query_only.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REPEATS}" --fasta-b "${FASTA_REFERENCE}" --no-cache \
  --out "${OUTPUT_DIR}/pair_repeats_vs_reference.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_DIVERGED}" --no-cache \
  --out "${OUTPUT_DIR}/pair_reference_vs_diverged.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_DIVERGED}" --fasta-b "${FASTA_REFERENCE}" --no-cache \
  --out "${OUTPUT_DIR}/pair_diverged_vs_reference.tsv"

echo "[5/12] Testing persistent cache hit, QC protein rejection, skani ANI & prefilter, and multi-pair modes..."
CACHE_ROOT="${OUTPUT_DIR}/cache"
"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" --cache-dir "${CACHE_ROOT}" \
  --out "${OUTPUT_DIR}/pair_reference_vs_repeats_cache_miss.tsv"
"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" --cache-dir "${CACHE_ROOT}" \
  --out "${OUTPUT_DIR}/pair_reference_vs_repeats_cache_hit.tsv"

printf ">invalid_protein\nMKTAYIAKQRQISFVKSHFSRQ\n" > "${OUTPUT_DIR}/invalid_protein.faa"
if "${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${OUTPUT_DIR}/invalid_protein.faa" --no-cache \
  --out "${OUTPUT_DIR}/should_fail.tsv" >/dev/null 2>&1; then
  echo "FAIL: Protein FASTA should have been rejected by QC!" >&2
  exit 1
fi
rm -f "${OUTPUT_DIR}/invalid_protein.faa" "${OUTPUT_DIR}/should_fail.tsv"

printf "%s\n%s\n%s\n" "${FASTA_REORDERED}" "${FASTA_REPEATS}" "${FASTA_DIVERGED}" > "${OUTPUT_DIR}/targets_list.txt"
"${DDDH_BIN}" query --query "${FASTA_REFERENCE}" --targets "${OUTPUT_DIR}/targets_list.txt" \
  --cache-dir "${CACHE_ROOT}" --jobs 3 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/query_mode.tsv" --manifest "${OUTPUT_DIR}/manifest_query.json"

"${DDDH_BIN}" all-vs-all --inputs "${SYNTHETIC_DIR}" --include-self \
  --cache-dir "${CACHE_ROOT}" --jobs 4 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/all_vs_all.tsv" \
  --matrix-out "${OUTPUT_DIR}/all_vs_all_d4_matrix.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_all_vs_all.json"

"${DDDH_BIN}" all-vs-all --inputs "${SYNTHETIC_DIR}" --include-self --ani --no-cache \
  --jobs 4 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/all_vs_all_with_ani.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_with_ani.json"

"${DDDH_BIN}" all-vs-all --inputs "${SYNTHETIC_DIR}" --include-self --prefilter-ani 80.0 --no-cache \
  --jobs 4 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/all_vs_all_prefiltered.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_prefiltered.json"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" \
  --prefilter-ani 96.0 --no-cache \
  --out "${OUTPUT_DIR}/pair_prefiltered_below_ani.tsv"

"${DDDH_BIN}" all-vs-all --inputs "${GUARDRAIL_DIR}" --no-cache \
  --jobs 4 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/guardrail_all_vs_all.tsv" \
  --manifest "${OUTPUT_DIR}/guardrail_manifest.json"

"${DDDH_WRAPPER_BIN}" all-vs-all --inputs "${GUARDRAIL_DIR}" --include-self \
  --ani --bootstrap 100 --calibrate --no-cache \
  --jobs 1 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/lpt_determinism_jobs1.tsv"

"${DDDH_WRAPPER_BIN}" all-vs-all --inputs "${GUARDRAIL_DIR}" --include-self \
  --ani --bootstrap 100 --calibrate --no-cache \
  --jobs 4 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/lpt_determinism_jobs4.tsv"

for worker_label in jobs1 jobs4; do
  awk -F'\t' '
    NR == 1 {
      skip_column_index = 0
      for (field_index = 1; field_index <= NF; field_index++) {
        if ($field_index == "elapsed_ms") {
          skip_column_index = field_index
        }
      }
    }
    {
      out_line = ""
      for (field_index = 1; field_index <= NF; field_index++) {
        if (field_index != skip_column_index) {
          out_line = (out_line == "" ? $field_index : out_line "\t" $field_index)
        }
      }
      print out_line
    }
  ' "${OUTPUT_DIR}/lpt_determinism_${worker_label}.tsv" > "${OUTPUT_DIR}/lpt_determinism_${worker_label}_no_elapsed.tsv"
done

if ! cmp -s "${OUTPUT_DIR}/lpt_determinism_jobs1_no_elapsed.tsv" "${OUTPUT_DIR}/lpt_determinism_jobs4_no_elapsed.tsv"; then
  echo "FAIL: --jobs 1 vs --jobs 4 TSV outputs diverged (excluding elapsed_ms)!" >&2
  diff -u "${OUTPUT_DIR}/lpt_determinism_jobs1_no_elapsed.tsv" "${OUTPUT_DIR}/lpt_determinism_jobs4_no_elapsed.tsv" >&2 || true
  exit 1
fi

REAL_MERIDIANIBACTER="${REPO_ROOT}/01_data/bacterial_genomes/GCA_003243975.1_ASM324397v1_genomic.fa"
REAL_EREMIOBACTER="${REPO_ROOT}/01_data/bacterial_genomes/GCA_003244105.1_ASM324410v1_genomic.fa"
if [[ -f "${REAL_MERIDIANIBACTER}" && -f "${REAL_EREMIOBACTER}" ]]; then
  echo "      Verifying SKANI_HIGH_ANI_LOW_AF & --prefilter-af on GCA_003243975.1 vs GCA_003244105.1..."
  "${DDDH_BIN}" pair --fasta-a "${REAL_MERIDIANIBACTER}" --fasta-b "${REAL_EREMIOBACTER}" \
    --ani --no-cache --threads-per-blast 2 \
    --out "${OUTPUT_DIR}/real_mobile_artifact_ani.tsv" \
    --manifest "${OUTPUT_DIR}/real_mobile_artifact_ani.manifest.json"
  "${DDDH_BIN}" pair --fasta-a "${REAL_MERIDIANIBACTER}" --fasta-b "${REAL_EREMIOBACTER}" \
    --prefilter-ani 80.0 --prefilter-af 10.0 --no-cache \
    --out "${OUTPUT_DIR}/real_mobile_artifact_prefiltered_af.tsv"
fi

printf "fasta_a\tfasta_b\n%s\t%s\n%s\t%s\n%s\t%s\n" \
  "${FASTA_REFERENCE}" "${FASTA_REPEATS}" \
  "${FASTA_REFERENCE}" "${FASTA_DIVERGED}" \
  "${FASTA_REPEATS}" "${FASTA_DIVERGED}" > "${OUTPUT_DIR}/batch_manifest.tsv"
"${DDDH_BIN}" batch --manifest-in "${OUTPUT_DIR}/batch_manifest.tsv" \
  --cache-dir "${CACHE_ROOT}" --jobs 3 --threads-per-blast 1 \
  --out "${OUTPUT_DIR}/batch_mode.tsv" --manifest "${OUTPUT_DIR}/manifest_batch.json"

echo "      Testing --engine nucmer backend and pure-Rust --bootstrap 100 invariants..."
"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REFERENCE}" \
  --engine nucmer --no-cache \
  --out "${OUTPUT_DIR}/pair_nucmer_self.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_nucmer_self.json"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REORDERED}" \
  --engine nucmer --no-cache \
  --out "${OUTPUT_DIR}/pair_nucmer_reordered.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" \
  --engine nucmer --cache-dir "${CACHE_ROOT}" \
  --out "${OUTPUT_DIR}/pair_nucmer_repeats_ab.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REPEATS}" --fasta-b "${FASTA_REFERENCE}" \
  --engine nucmer --cache-dir "${CACHE_ROOT}" \
  --out "${OUTPUT_DIR}/pair_nucmer_repeats_ba.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REFERENCE}" \
  --bootstrap 100 --no-cache \
  --out "${OUTPUT_DIR}/pair_boot_self.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" \
  --bootstrap 100 --cache-dir "${CACHE_ROOT}" \
  --out "${OUTPUT_DIR}/pair_boot_repeats_upgrade.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_REPEATS}" \
  --bootstrap 100 --cache-dir "${CACHE_ROOT}" \
  --out "${OUTPUT_DIR}/pair_boot_repeats_hit.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REPEATS}" --fasta-b "${FASTA_REFERENCE}" \
  --bootstrap 100 --no-cache \
  --out "${OUTPUT_DIR}/pair_boot_repeats_ba.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_REFERENCE}" --fasta-b "${FASTA_DIVERGED}" \
  --bootstrap 100 --no-cache \
  --out "${OUTPUT_DIR}/pair_boot_diverged_ab.tsv"

"${DDDH_BIN}" pair --fasta-a "${FASTA_DIVERGED}" --fasta-b "${FASTA_REFERENCE}" \
  --bootstrap 100 --no-cache \
  --out "${OUTPUT_DIR}/pair_boot_diverged_ba.tsv"

echo "[6/12] Verifying mathematical assertions, skani integration, & SHA-256 provenance via R..."
EXPECTED_REFERENCE_SHA256="$(sha256sum "${FASTA_REFERENCE}" | awk '{print $1}')"
Rscript - "${OUTPUT_DIR}" "${EXPECTED_REFERENCE_SHA256}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})
cli_args <- commandArgs(trailingOnly = TRUE)
output_dir <- cli_args[1]
expected_sha256 <- cli_args[2]

reference_self <- fread(file.path(output_dir, "pair_reference_self.tsv"))
reference_reordered <- fread(file.path(output_dir, "pair_reference_vs_reordered.tsv"))
reference_repeats <- fread(file.path(output_dir, "pair_reference_vs_repeats.tsv"))
reference_repeats_query_only <- fread(file.path(output_dir, "pair_reference_vs_repeats_query_only.tsv"))
repeats_reference <- fread(file.path(output_dir, "pair_repeats_vs_reference.tsv"))
reference_diverged <- fread(file.path(output_dir, "pair_reference_vs_diverged.tsv"))
diverged_reference <- fread(file.path(output_dir, "pair_diverged_vs_reference.tsv"))
cache_miss_row <- fread(file.path(output_dir, "pair_reference_vs_repeats_cache_miss.tsv"))
cache_hit_row  <- fread(file.path(output_dir, "pair_reference_vs_repeats_cache_hit.tsv"))
manifest_self <- fromJSON(file.path(output_dir, "manifest_reference_self.json"))
ani_table <- fread(file.path(output_dir, "all_vs_all_with_ani.tsv"))
prefiltered_table <- fread(file.path(output_dir, "all_vs_all_prefiltered.tsv"))
prefiltered_below_ani_row <- fread(file.path(output_dir, "pair_prefiltered_below_ani.tsv"))
guardrail_table <- fread(file.path(output_dir, "guardrail_all_vs_all.tsv"))
guardrail_manifest <- fromJSON(file.path(output_dir, "guardrail_manifest.json"))

# 1. File SHA256 matches system sha256sum
stopifnot(manifest_self$genomes$file_sha256[1] == expected_sha256)

# 2. Self-comparison
stopifnot(reference_self$hsp_count_raw > 2)
stopifnot(
  reference_self$d0 == 0.0,
  reference_self$d4 == 0.0,
  reference_self$d6 == 0.0,
  reference_self$delta_gc == 0.0
)
stopifnot(abs(reference_self$cov_query - 1.0) < 1e-9, abs(reference_self$cov_ref - 1.0) < 1e-9)

# 3. Contig reorder & formatting invariance
stopifnot(reference_reordered$hash_query == reference_reordered$hash_ref)
stopifnot(reference_reordered$d0 == 0.0, reference_reordered$d4 == 0.0, reference_reordered$d6 == 0.0)

# 4. Exact symmetry
stopifnot(reference_repeats$pair_id == repeats_reference$pair_id)
stopifnot(
  reference_repeats$d0 == repeats_reference$d0,
  reference_repeats$d4 == repeats_reference$d4,
  reference_repeats$d6 == repeats_reference$d6,
  reference_repeats$delta_gc == repeats_reference$delta_gc
)
stopifnot(
  abs(reference_repeats$cov_query - repeats_reference$cov_ref) < 1e-9,
  abs(reference_repeats$cov_ref - repeats_reference$cov_query) < 1e-9
)
stopifnot(reference_diverged$pair_id == diverged_reference$pair_id)
stopifnot(
  reference_diverged$d0 == diverged_reference$d0,
  reference_diverged$d4 == diverged_reference$d4,
  reference_diverged$d6 == diverged_reference$d6,
  reference_diverged$delta_gc == diverged_reference$delta_gc
)

# 5. Dual vs Query-only repeat exclusion check
stopifnot(reference_repeats$cov_query <= 1.0, reference_repeats$cov_ref <= (24000.0 / 26500.0) + 0.005)
stopifnot(
  reference_repeats$d4 >= 0.040 && reference_repeats$d4 <= 0.060,
  reference_repeats$d0 > 0.03 && reference_repeats$d6 > reference_repeats$d4
)
stopifnot(reference_repeats_query_only$hsp_len_sum > reference_repeats$hsp_len_sum)

# 6. Diverged ~72% identity + shifted GC + unshared accessory
stopifnot(
  reference_diverged$d4 >= 0.24 && reference_diverged$d4 <= 0.34,
  reference_diverged$d0 >= 0.20 && reference_diverged$d0 <= 0.35,
  reference_diverged$delta_gc > 1.0
)

# 7. Cache hit behavior
stopifnot(!isTRUE(cache_miss_row$cache_hit), isTRUE(cache_hit_row$cache_hit), cache_miss_row$d4 == cache_hit_row$d4)

# 8. skani --ani non-skipping companion columns + qc_flags presence
stopifnot(all(c("status", "qc_flags", "skani_ani", "skani_af_query", "skani_af_ref") %in% names(ani_table)))
stopifnot(all(ani_table$status == "OK"), all(is.finite(ani_table$d4)))
diverged_ani_mask <- (ani_table$query_label == "synthetic_72pct_partial_gc_shift") !=
  (ani_table$ref_label == "synthetic_72pct_partial_gc_shift")
stopifnot(all(grepl("DELTA_GC_GT_1PCT", ani_table$qc_flags[diverged_ani_mask], fixed = TRUE)))
repeats_ani_row <- ani_table[
  (query_label == "synthetic_reference_genome" & ref_label == "synthetic_95pct_extra_repeats") |
    (query_label == "synthetic_95pct_extra_repeats" & ref_label == "synthetic_reference_genome")
]
stopifnot(nrow(repeats_ani_row) == 1L)
stopifnot(repeats_ani_row$skani_ani >= 94.0 && repeats_ani_row$skani_ani <= 96.0)

# 9. skani --prefilter-ani classifications: NO_SKANI_HIT vs BELOW_ANI_CUTOFF
is_distant_diverged_pair <- (
  (prefiltered_table$query_label == "synthetic_72pct_partial_gc_shift") !=
    (prefiltered_table$ref_label == "synthetic_72pct_partial_gc_shift")
)
stopifnot(sum(is_distant_diverged_pair) == 3L)
stopifnot(all(prefiltered_table$status[is_distant_diverged_pair] == "PREFILTERED_NO_SKANI_HIT"))
stopifnot(all(
  is.na(prefiltered_table$d0[is_distant_diverged_pair]) &
    is.na(prefiltered_table$d4[is_distant_diverged_pair]) &
    is.na(prefiltered_table$d6[is_distant_diverged_pair])
))
stopifnot(
  all(prefiltered_table$status[!is_distant_diverged_pair] == "OK"),
  all(is.finite(prefiltered_table$d4[!is_distant_diverged_pair]))
)
stopifnot(
  prefiltered_below_ani_row$status == "PREFILTERED_BELOW_ANI_CUTOFF",
  is.na(prefiltered_below_ani_row$d4),
  is.finite(prefiltered_below_ani_row$skani_ani),
  prefiltered_below_ani_row$skani_ani < 96.0
)

# 10. Low-coverage d4 guardrail flag & manifest summary
low_cov_ref_row <- guardrail_table[
  (query_label == "synthetic_reference_genome" & ref_label == "synthetic_low_cov_shared_island") |
    (query_label == "synthetic_low_cov_shared_island" & ref_label == "synthetic_reference_genome")
]
stopifnot(nrow(low_cov_ref_row) == 1L)
stopifnot(
  low_cov_ref_row$status == "OK",
  low_cov_ref_row$mean_cov < 0.05,
  low_cov_ref_row$d4 < 0.01,
  grepl("LOW_COVERAGE_D4_UNRELIABLE", low_cov_ref_row$qc_flags, fixed = TRUE)
)
stopifnot(guardrail_manifest$summary$qc_flag_counts$LOW_COVERAGE_D4_UNRELIABLE >= 1L)

# 10b. Verify --jobs 1 vs --jobs 4 LPT determinism (exact caller row order + identical values)
lpt_jobs1_table <- fread(file.path(output_dir, "lpt_determinism_jobs1.tsv"))
lpt_jobs4_table <- fread(file.path(output_dir, "lpt_determinism_jobs4.tsv"))
lpt_jobs1_table[, elapsed_ms := NULL]
lpt_jobs4_table[, elapsed_ms := NULL]
stopifnot(identical(lpt_jobs1_table, lpt_jobs4_table), nrow(lpt_jobs1_table) == 10L)

# 11. Real shared-mobile-element artifact (GCA_003243975.1 vs GCA_003244105.1) when genomes present
real_ani_path <- file.path(output_dir, "real_mobile_artifact_ani.tsv")
real_prefiltered_path <- file.path(output_dir, "real_mobile_artifact_prefiltered_af.tsv")
if (file.exists(real_ani_path) && file.exists(real_prefiltered_path)) {
  real_ani_row <- fread(real_ani_path)
  real_prefiltered_row <- fread(real_prefiltered_path)
  stopifnot(
    real_ani_row$status == "OK",
    real_ani_row$skani_ani >= 95.0,
    min(real_ani_row$skani_af_query, real_ani_row$skani_af_ref) < 10.0,
    grepl("SKANI_HIGH_ANI_LOW_AF", real_ani_row$qc_flags, fixed = TRUE),
    grepl("DELTA_GC_GT_1PCT", real_ani_row$qc_flags, fixed = TRUE)
  )
  stopifnot(
    real_prefiltered_row$status == "PREFILTERED_BELOW_AF_CUTOFF",
    is.na(real_prefiltered_row$d0),
    is.na(real_prefiltered_row$d4),
    is.na(real_prefiltered_row$d6),
    real_prefiltered_row$skani_ani >= 95.0,
    min(real_prefiltered_row$skani_af_query, real_prefiltered_row$skani_af_ref) < 10.0,
    grepl("SKANI_HIGH_ANI_LOW_AF", real_prefiltered_row$qc_flags, fixed = TRUE),
    grepl("DELTA_GC_GT_1PCT", real_prefiltered_row$qc_flags, fixed = TRUE)
  )
  cat(sprintf(
    "  [Real Low-AF Pair]  skani_ani=%.2f min_af=%.2f qc_flags=%s | prefilter_status=%s\n",
    real_ani_row$skani_ani,
    min(real_ani_row$skani_af_query, real_ani_row$skani_af_ref),
    real_ani_row$qc_flags,
    real_prefiltered_row$status
  ))
}

cat("ALL ASSERTIONS PASSED:\n")
cat(sprintf(
  "  [Ref vs Self]       d0=%.6f d4=%.6f d6=%.6f raw_hsps=%d trimmed_hsps=%d cov=%.4f\n",
  reference_self$d0, reference_self$d4, reference_self$d6,
  reference_self$hsp_count_raw, reference_self$hsp_count_trimmed, reference_self$cov_query
))
cat(sprintf(
  "  [Ref vs Reordered]  hash_eq=%s d4=%.6f\n",
  reference_reordered$hash_query == reference_reordered$hash_ref, reference_reordered$d4
))
cat(sprintf(
  "  [Ref vs 95%% Rep]    d0=%.6f d4=%.6f d6=%.6f cov_rep=%.4f | h_dual=%.0f h_qonly=%.0f | skani_ani=%.2f\n",
  reference_repeats$d0, reference_repeats$d4, reference_repeats$d6,
  reference_repeats$cov_ref, reference_repeats$hsp_len_sum,
  reference_repeats_query_only$hsp_len_sum, repeats_ani_row$skani_ani
))
cat(sprintf(
  "  [Ref vs 72%% Div]    d0=%.6f d4=%.6f d6=%.6f delta_gc=%.4f | prefilter_status=%s\n",
  reference_diverged$d0, reference_diverged$d4, reference_diverged$d6,
  reference_diverged$delta_gc, prefiltered_table[is_distant_diverged_pair]$status[1]
))

# 12. Modular --engine nucmer invariants & isolated param_hash caching
nucmer_self <- fread(file.path(output_dir, "pair_nucmer_self.tsv"))
nucmer_reordered <- fread(file.path(output_dir, "pair_nucmer_reordered.tsv"))
nucmer_forward_table <- fread(file.path(output_dir, "pair_nucmer_repeats_ab.tsv"))
nucmer_reverse_table <- fread(file.path(output_dir, "pair_nucmer_repeats_ba.tsv"))
nucmer_manifest <- fromJSON(file.path(output_dir, "manifest_nucmer_self.json"))
stopifnot(
  nucmer_self$engine == "nucmer:maxmatch",
  nucmer_self$trim_mode == "interval_proportional",
  nucmer_self$d0 == 0.0,
  nucmer_self$d4 == 0.0,
  nucmer_self$d6 == 0.0,
  nucmer_manifest$engine == "nucmer",
  !is.null(nucmer_manifest$nucmer_version)
)
stopifnot(
  nucmer_reordered$d0 == 0.0,
  nucmer_reordered$d4 == 0.0,
  nucmer_reordered$d6 == 0.0
)
stopifnot(
  !isTRUE(nucmer_forward_table$cache_hit),
  isTRUE(nucmer_reverse_table$cache_hit),
  nucmer_forward_table$d0 == nucmer_reverse_table$d0,
  nucmer_forward_table$d4 == nucmer_reverse_table$d4,
  nucmer_forward_table$d6 == nucmer_reverse_table$d6,
  nucmer_forward_table$cov_query <= 1.0,
  nucmer_forward_table$cov_ref <= (24000.0 / 26500.0) + 0.005,
  nucmer_forward_table$d4 >= 0.040 && nucmer_forward_table$d4 <= 0.060,
  nucmer_forward_table$param_hash != reference_repeats$param_hash
)

# 13. Pure-Rust --bootstrap 100 determinism, symmetry, bounds, & cache auto-upgrade
boot_self <- fread(file.path(output_dir, "pair_boot_self.tsv"))
bootstrap_upgrade_table <- fread(file.path(output_dir, "pair_boot_repeats_upgrade.tsv"))
boot_hit <- fread(file.path(output_dir, "pair_boot_repeats_hit.tsv"))
bootstrap_reverse_table <- fread(file.path(output_dir, "pair_boot_repeats_ba.tsv"))
bootstrap_diverged_forward_table <- fread(file.path(output_dir, "pair_boot_diverged_ab.tsv"))
bootstrap_diverged_reverse_table <- fread(file.path(output_dir, "pair_boot_diverged_ba.tsv"))
stopifnot(
  boot_self$d4_boot_low == 0.0,
  boot_self$d4_boot_high == 0.0,
  boot_self$d4_boot_sd == 0.0,
  boot_self$d0_boot_low >= 0.0 && boot_self$d0_boot_low <= boot_self$d0 && boot_self$d0 <= boot_self$d0_boot_high
)
stopifnot(
  !isTRUE(bootstrap_upgrade_table$cache_hit),
  isTRUE(boot_hit$cache_hit),
  bootstrap_upgrade_table$d4 == boot_hit$d4,
  bootstrap_upgrade_table$d4_boot_low == boot_hit$d4_boot_low,
  bootstrap_upgrade_table$d4_boot_high == boot_hit$d4_boot_high,
  bootstrap_upgrade_table$d4_boot_sd == boot_hit$d4_boot_sd,
  bootstrap_upgrade_table$d0_boot_low == bootstrap_reverse_table$d0_boot_low,
  bootstrap_upgrade_table$d0_boot_high == bootstrap_reverse_table$d0_boot_high,
  bootstrap_upgrade_table$d4_boot_low == bootstrap_reverse_table$d4_boot_low,
  bootstrap_upgrade_table$d4_boot_high == bootstrap_reverse_table$d4_boot_high,
  bootstrap_upgrade_table$d4_boot_sd == bootstrap_reverse_table$d4_boot_sd,
  bootstrap_upgrade_table$d6_boot_low == bootstrap_reverse_table$d6_boot_low,
  bootstrap_upgrade_table$d6_boot_high == bootstrap_reverse_table$d6_boot_high,
  bootstrap_upgrade_table$d0_boot_high > bootstrap_upgrade_table$d0_boot_low,
  bootstrap_upgrade_table$d4_boot_low <= bootstrap_upgrade_table$d4 && bootstrap_upgrade_table$d4 <= bootstrap_upgrade_table$d4_boot_high,
  bootstrap_upgrade_table$d0_boot_low <= bootstrap_upgrade_table$d0 && bootstrap_upgrade_table$d0 <= bootstrap_upgrade_table$d0_boot_high,
  bootstrap_upgrade_table$d6_boot_low <= bootstrap_upgrade_table$d6 && bootstrap_upgrade_table$d6 <= bootstrap_upgrade_table$d6_boot_high
)
stopifnot(
  bootstrap_diverged_forward_table$d4_boot_sd > 0.0,
  bootstrap_diverged_forward_table$d4_boot_low <= bootstrap_diverged_forward_table$d4 && bootstrap_diverged_forward_table$d4 <= bootstrap_diverged_forward_table$d4_boot_high,
  bootstrap_diverged_forward_table$d0_boot_low <= bootstrap_diverged_forward_table$d0 && bootstrap_diverged_forward_table$d0 <= bootstrap_diverged_forward_table$d0_boot_high,
  bootstrap_diverged_forward_table$d6_boot_low <= bootstrap_diverged_forward_table$d6 && bootstrap_diverged_forward_table$d6 <= bootstrap_diverged_forward_table$d6_boot_high,
  bootstrap_diverged_forward_table$d0_boot_low == bootstrap_diverged_reverse_table$d0_boot_low,
  bootstrap_diverged_forward_table$d0_boot_high == bootstrap_diverged_reverse_table$d0_boot_high,
  bootstrap_diverged_forward_table$d4_boot_low == bootstrap_diverged_reverse_table$d4_boot_low,
  bootstrap_diverged_forward_table$d4_boot_high == bootstrap_diverged_reverse_table$d4_boot_high,
  bootstrap_diverged_forward_table$d4_boot_sd == bootstrap_diverged_reverse_table$d4_boot_sd,
  bootstrap_diverged_forward_table$d6_boot_low == bootstrap_diverged_reverse_table$d6_boot_low,
  bootstrap_diverged_forward_table$d6_boot_high == bootstrap_diverged_reverse_table$d6_boot_high
)
cat(sprintf(
  "  [nucmer & boot]     nucmer_d4=%.6f (param_hash_iso=TRUE) | div_d4_boot=[%.6f, %.6f] sd=%.6f\n",
  nucmer_forward_table$d4, bootstrap_diverged_forward_table$d4_boot_low, bootstrap_diverged_forward_table$d4_boot_high, bootstrap_diverged_forward_table$d4_boot_sd
))
RSCRIPT

echo "[7/12] Exercising R downstream pipeline (SQLite/Parquet, GLM stub + mock benchmark + Stage C skani, FastME tree)..."
Rscript "${REPO_ROOT}/02_scripts/R/cache_store.R" \
  --tsv "${OUTPUT_DIR}/all_vs_all_with_ani.tsv" \
  --manifest "${OUTPUT_DIR}/manifest_with_ani.json" \
  --sqlite "${OUTPUT_DIR}/pair_cache.sqlite" \
  --parquet-out "${OUTPUT_DIR}/all_vs_all.parquet"

Rscript "${REPO_ROOT}/02_scripts/R/calibrate_dddh.R" \
  --mode stub-check \
  --local-tsv "${OUTPUT_DIR}/all_vs_all_with_ani.tsv" \
  --out-tsv "${OUTPUT_DIR}/all_vs_all_stub_calibrated.tsv"

Rscript - "${OUTPUT_DIR}" <<'RSCRIPT'
library(data.table)
output_dir <- commandArgs(trailingOnly = TRUE)[1]
input_pairs <- fread(file.path(output_dir, "all_vs_all_with_ani.tsv"))
mock_benchmark <- input_pairs[, .(
  pair_label = paste0(query_label, "_vs_", ref_label),
  query_fasta = query_label,
  ref_fasta = ref_label,
  ggdc_d0 = d0,
  ggdc_dddh_f1 = ifelse(d0 <= 0, 100, ifelse(d0 >= 1, 0, round(100 * plogis(-1.7 - 1.1 * log(pmax(d0, 1e-6))), 2))),
  ggdc_ci_low_f1 = pmax(0, ifelse(d0 <= 0, 100, ifelse(d0 >= 1, 0, round(100 * plogis(-1.7 - 1.1 * log(pmax(d0, 1e-6))) - 2.5, 2)))),
  ggdc_ci_high_f1 = pmin(100, ifelse(d0 <= 0, 100, ifelse(d0 >= 1, 0, round(100 * plogis(-1.7 - 1.1 * log(pmax(d0, 1e-6))) + 2.5, 2)))),
  ggdc_prob70_f1 = round(100 * plogis(3.5 - 20.0 * d0), 2),
  ggdc_d4 = d4,
  ggdc_dddh_f2 = ifelse(d4 <= 0, 100, ifelse(d4 >= 1, 0, round(100 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))), 2))),
  ggdc_ci_low_f2 = pmax(0, ifelse(d4 <= 0, 100, ifelse(d4 >= 1, 0, round(100 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))) - 2.5, 2)))),
  ggdc_ci_high_f2 = pmin(100, ifelse(d4 <= 0, 100, ifelse(d4 >= 1, 0, round(100 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))) + 2.5, 2)))),
  ggdc_prob70_f2 = round(100 * plogis(4.08 - 77.1 * d4), 2),
  ggdc_d6 = d6,
  ggdc_dddh_f3 = ifelse(d6 <= 0, 100, ifelse(d6 >= 1, 0, round(100 * plogis(-2.1 - 1.15 * log(pmax(d6, 1e-6))), 2))),
  ggdc_ci_low_f3 = pmax(0, ifelse(d6 <= 0, 100, ifelse(d6 >= 1, 0, round(100 * plogis(-2.1 - 1.15 * log(pmax(d6, 1e-6))) - 2.5, 2)))),
  ggdc_ci_high_f3 = pmin(100, ifelse(d6 <= 0, 100, ifelse(d6 >= 1, 0, round(100 * plogis(-2.1 - 1.15 * log(pmax(d6, 1e-6))) + 2.5, 2)))),
  ggdc_prob70_f3 = round(100 * plogis(3.8 - 22.0 * d6), 2),
  ggdc_delta_gc = delta_gc
)]
fwrite(mock_benchmark, file.path(output_dir, "mock_ggdc_benchmark.tsv"), sep = "\t")
RSCRIPT

Rscript "${REPO_ROOT}/02_scripts/R/calibrate_dddh.R" \
  --mode fit \
  --local-tsv "${OUTPUT_DIR}/all_vs_all_with_ani.tsv" \
  --benchmark-tsv "${OUTPUT_DIR}/mock_ggdc_benchmark.tsv" \
  --model-rds "${OUTPUT_DIR}/mock_glm_model.rds" \
  --out-json "${OUTPUT_DIR}/mock_glm_fit.json" \
  --boot-reps 50

Rscript "${REPO_ROOT}/02_scripts/R/calibrate_dddh.R" \
  --mode predict \
  --local-tsv "${OUTPUT_DIR}/all_vs_all_with_ani.tsv" \
  --model-rds "${OUTPUT_DIR}/mock_glm_model.rds" \
  --out-tsv "${OUTPUT_DIR}/all_vs_all_mock_calibrated.tsv"

Rscript "${REPO_ROOT}/02_scripts/R/validate_benchmark.R" \
  --local-tsv "${OUTPUT_DIR}/all_vs_all_mock_calibrated.tsv" \
  --benchmark-tsv "${OUTPUT_DIR}/mock_ggdc_benchmark.tsv" \
  --out-dir "${OUTPUT_DIR}/mock_validation"

Rscript "${REPO_ROOT}/02_scripts/R/cluster_and_tree.R" \
  --tsv "${OUTPUT_DIR}/all_vs_all_with_ani.tsv" \
  --metric d4 \
  --d4-cutoff 0.06 \
  --matrix-out "${OUTPUT_DIR}/r_distance_d4_matrix.tsv" \
  --tree-out "${OUTPUT_DIR}/fastme_tree.nwk" \
  --clusters-out "${OUTPUT_DIR}/d4_clusters.tsv"

Rscript "${REPO_ROOT}/02_scripts/R/cluster_and_tree.R" \
  --tsv "${OUTPUT_DIR}/guardrail_all_vs_all.tsv" \
  --metric d4 \
  --d4-cutoff 0.03 \
  --low-cov-d4-action warn_only \
  --tree-out "${OUTPUT_DIR}/guardrail_warn_only_tree.nwk" \
  --clusters-out "${OUTPUT_DIR}/guardrail_warn_only_clusters.tsv"

Rscript "${REPO_ROOT}/02_scripts/R/cluster_and_tree.R" \
  --tsv "${OUTPUT_DIR}/guardrail_all_vs_all.tsv" \
  --metric d4 \
  --d4-cutoff 0.03 \
  --low-cov-d4-action mask_to_one \
  --clamp-negative-branches TRUE \
  --tree-out "${OUTPUT_DIR}/guardrail_masked_tree.nwk" \
  --clusters-out "${OUTPUT_DIR}/guardrail_masked_clusters.tsv"

# Verify SQLite upsert never overwrites an existing OK row with PREFILTERED_* rows
# and ingests --bootstrap 100 interval columns cleanly
Rscript "${REPO_ROOT}/02_scripts/R/cache_store.R" \
  --tsv "${OUTPUT_DIR}/pair_boot_diverged_ab.tsv" \
  --sqlite "${OUTPUT_DIR}/pair_cache.sqlite"

Rscript "${REPO_ROOT}/02_scripts/R/cache_store.R" \
  --tsv "${OUTPUT_DIR}/all_vs_all_prefiltered.tsv" \
  --sqlite "${OUTPUT_DIR}/pair_cache.sqlite" \
  --parquet-out "${OUTPUT_DIR}/all_vs_all_post_prefilter.parquet"

echo "[8/12] Verifying SQLite cache guardrails, bootstrap columns, low-cov masking, & Stage C 2D grid..."
Rscript - "${OUTPUT_DIR}" <<'RSCRIPT'
library(DBI)
library(RSQLite)
library(data.table)
library(jsonlite)
output_dir <- commandArgs(trailingOnly = TRUE)[1]
sqlite_connection <- dbConnect(SQLite(), file.path(output_dir, "pair_cache.sqlite"))
on.exit(dbDisconnect(sqlite_connection), add = TRUE)
pair_count <- dbGetQuery(sqlite_connection, "SELECT COUNT(*) AS row_count FROM pair_distances")$row_count[1]
ok_count <- dbGetQuery(
  sqlite_connection,
  "SELECT COUNT(*) AS row_count FROM pair_distances WHERE status = 'OK' AND d4 IS NOT NULL"
)$row_count[1]
qc_col_count <- dbGetQuery(
  sqlite_connection,
  "SELECT COUNT(*) AS row_count FROM pair_distances WHERE qc_flags IS NOT NULL"
)$row_count[1]
skani_count <- dbGetQuery(
  sqlite_connection,
  "SELECT COUNT(*) AS row_count FROM pair_distances WHERE skani_ani IS NOT NULL"
)$row_count[1]
boot_sqlite_count <- dbGetQuery(
  sqlite_connection,
  "SELECT COUNT(*) AS row_count FROM pair_distances WHERE d4_boot_low IS NOT NULL AND d4_boot_high IS NOT NULL AND d4_boot_sd IS NOT NULL"
)$row_count[1]
stopifnot(pair_count == 6L, ok_count == 6L, qc_col_count == 6L, skani_count >= 3L, boot_sqlite_count >= 1L)

warn_clusters <- fread(file.path(output_dir, "guardrail_warn_only_clusters.tsv"))
masked_clusters <- fread(file.path(output_dir, "guardrail_masked_clusters.tsv"))
warn_ref_cluster <- warn_clusters[genome == "synthetic_reference_genome"]$cluster_id[1]
warn_island_cluster <- warn_clusters[genome == "synthetic_low_cov_shared_island"]$cluster_id[1]
masked_ref_cluster <- masked_clusters[genome == "synthetic_reference_genome"]$cluster_id[1]
masked_island_cluster <- masked_clusters[genome == "synthetic_low_cov_shared_island"]$cluster_id[1]
stopifnot(warn_ref_cluster == warn_island_cluster)
stopifnot(masked_ref_cluster != masked_island_cluster)

validation_summary <- fromJSON(file.path(output_dir, "mock_validation", "validation_summary.json"))
stopifnot(isTRUE(validation_summary$stage_c_skani_prefilter$available))
stopifnot(isTRUE(validation_summary$stage_c_skani_prefilter$af_available))
stopifnot(nrow(validation_summary$stage_c_skani_prefilter$grid_2d) == 25L)
cat(sprintf(
  "      SQLite rows=%d (OK preserved=%d, qc_flags=%d, skani_ani=%d) | low-cov masking verified | Stage C 2D grid verified (%d cells)\n",
  pair_count, ok_count, qc_col_count, skani_count, nrow(validation_summary$stage_c_skani_prefilter$grid_2d)
))
RSCRIPT

echo "[9/12] Exercising GGDC 3.0 bundler, CSV ingester, Pareto scorer, & --supplement-genome-dir..."
GGDC_BUNDLES_DIR="${OUTPUT_DIR}/ggdc_bundles_test"
Rscript "${REPO_ROOT}/02_scripts/R/prepare_ggdc_submissions.R" \
  --manifest-in "${OUTPUT_DIR}/batch_manifest.tsv" \
  --out-dir "${GGDC_BUNDLES_DIR}"

SWEEP_MINI_MANIFEST="${OUTPUT_DIR}/sweep_mini_manifest.tsv"
FASTA_GUARDRAIL_ISLAND="${GUARDRAIL_DIR}/synthetic_low_cov_shared_island.fna"
printf "fasta_a\tfasta_b\tstratum\n%s\t%s\tS1_subspecies_high_ani\n%s\t%s\tS2_species_boundary\n%s\t%s\tS3_intragenus_distinct\n%s\t%s\tS4_stress_artifact_distant\n%s\t%s\tS3_intragenus_distinct\n%s\t%s\tS4_stress_artifact_distant\n" \
  "${FASTA_REFERENCE}" "${FASTA_REORDERED}" \
  "${FASTA_REFERENCE}" "${FASTA_REPEATS}" \
  "${FASTA_REFERENCE}" "${FASTA_DIVERGED}" \
  "${FASTA_REFERENCE}" "${FASTA_GUARDRAIL_ISLAND}" \
  "${FASTA_REPEATS}" "${FASTA_DIVERGED}" \
  "${FASTA_REPEATS}" "${FASTA_GUARDRAIL_ISLAND}" > "${SWEEP_MINI_MANIFEST}"

SWEEP_MINI_DIR="${OUTPUT_DIR}/sweep_mini_out"
bash "${REPO_ROOT}/02_scripts/tests/run_parameter_sensitivity_sweep.sh" \
  --manifest-in "${SWEEP_MINI_MANIFEST}" \
  --out-dir "${SWEEP_MINI_DIR}" \
  --profiles "baseline,word_size_28,word_size_38" \
  --jobs 2

if [[ -d "${SWEEP_MINI_DIR}/sweep_runs/hsp_cache" ]]; then
  echo "FAIL: temporary sweep_runs/hsp_cache should have been cleaned up on exit" >&2
  exit 1
fi
for expected_profile in baseline word_size_28 word_size_38; do
  if [[ ! -s "${SWEEP_MINI_DIR}/sweep_profiles/${expected_profile}.tsv" ]]; then
    echo "FAIL: missing persisted profile TSV ${SWEEP_MINI_DIR}/sweep_profiles/${expected_profile}.tsv" >&2
    exit 1
  fi
done

MOCK_GGDC_CSV_DIR="${OUTPUT_DIR}/mock_ggdc_csvs"
mkdir -p "${MOCK_GGDC_CSV_DIR}"
Rscript - "${SWEEP_MINI_DIR}/sweep_profiles/baseline.tsv" "${MOCK_GGDC_CSV_DIR}/ggdc_export.csv" "${MOCK_GGDC_CSV_DIR}/ggdc_grouped_export.csv" <<'RSCRIPT'
library(data.table)
cli_args <- commandArgs(trailingOnly = TRUE)
baseline_rows <- fread(cli_args[1])

# Reverse query/ref order on alternating rows, drop .fna extensions, and emit log-logistic GGDC 3.0 values
csv_rows <- baseline_rows[, .(
  `Query genome` = ifelse(seq_len(.N) %% 2L == 1L, ref_label, query_label),
  `Reference genome` = ifelse(seq_len(.N) %% 2L == 1L, query_label, ref_label),
  `dDDH (d0, in %)` = ifelse(d0 <= 0, 100.0, ifelse(d0 >= 1, 0.0, round(100.0 * plogis(-1.7 - 1.1 * log(pmax(d0, 1e-6))), 1))),
  `C.I. (d0, in %)` = sprintf("[%.1f - %.1f]",
                              pmax(0, ifelse(d0 <= 0, 100.0, ifelse(d0 >= 1, 0.0, round(100.0 * plogis(-1.7 - 1.1 * log(pmax(d0, 1e-6))) - 2.5, 1)))),
                              pmin(100, ifelse(d0 <= 0, 100.0, ifelse(d0 >= 1, 0.0, round(100.0 * plogis(-1.7 - 1.1 * log(pmax(d0, 1e-6))) + 2.5, 1))))),
  `Distance (d0)` = round(d0, 6),
  `Prob. DDH >= 70% (d0)` = round(100.0 * plogis(4.0 - 70.0 * d0), 2),
  `dDDH (d4, in %)` = ifelse(d4 <= 0, 100.0, ifelse(d4 >= 1, 0.0, round(100.0 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))), 1))),
  `C.I. (d4, in %)` = ifelse(seq_len(.N) %% 2L == 1L,
                             sprintf("[%.1f..%.1f]",
                                     pmax(0, ifelse(d4 <= 0, 100.0, ifelse(d4 >= 1, 0.0, round(100.0 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))) - 2.5, 1)))),
                                     pmin(100, ifelse(d4 <= 0, 100.0, ifelse(d4 >= 1, 0.0, round(100.0 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))) + 2.5, 1))))),
                             sprintf("[%.1f - %.1f]",
                                     pmax(0, ifelse(d4 <= 0, 100.0, ifelse(d4 >= 1, 0.0, round(100.0 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))) - 2.5, 1)))),
                                     pmin(100, ifelse(d4 <= 0, 100.0, ifelse(d4 >= 1, 0.0, round(100.0 * plogis(-3.26 - 1.24 * log(pmax(d4, 1e-6))) + 2.5, 1)))))),
  `Distance (d4)` = round(d4, 6),
  `Prob. DDH >= 70% (d4)` = round(100.0 * plogis(4.08 - 77.1 * d4), 2),
  `dDDH (d6, in %)` = ifelse(d6 <= 0, 100.0, ifelse(d6 >= 1, 0.0, round(100.0 * plogis(-2.1 - 1.15 * log(pmax(d6, 1e-6))), 1))),
  `C.I. (d6, in %)` = sprintf("[%.1f - %.1f]",
                              pmax(0, ifelse(d6 <= 0, 100.0, ifelse(d6 >= 1, 0.0, round(100.0 * plogis(-2.1 - 1.15 * log(pmax(d6, 1e-6))) - 2.5, 1)))),
                              pmin(100, ifelse(d6 <= 0, 100.0, ifelse(d6 >= 1, 0.0, round(100.0 * plogis(-2.1 - 1.15 * log(pmax(d6, 1e-6))) + 2.5, 1))))),
  `Distance (d6)` = round(d6, 6),
  `Prob. DDH >= 70% (d6)` = round(100.0 * plogis(4.0 - 72.0 * d6), 2),
  `G+C content difference (in %)` = round(delta_gc, 4)
)]
fwrite(csv_rows[1:4, .(
  `Query genome`,
  `Reference genome`,
  `dDDH (d0, in %)`,
  `C.I. (d0, in %)`,
  `Distance (d0)`,
  `dDDH (d4, in %)`,
  `C.I. (d4, in %)`,
  `Distance (d4)`,
  `dDDH (d6, in %)`,
  `C.I. (d6, in %)`,
  `Distance (d6)`,
  `G+C content difference (in %)`
)], cli_args[2])

# Emit remaining 2 rows in exact real 15-column GGDC 3.0 format (blank Row-2 Col-15, [low - high%], Prob. DDH >= 70%, CRLF)
grouped_header_line <- ",,Formula 1,,,,Formula 2,,,,Formula 3,,,,G+C difference"
sub_header_line <- "Query genome,Reference genome,DDH,Model C.I.,Distance,Prob. DDH >= 70%,DDH,Model C.I.,Distance,Prob. DDH >= 70%,DDH,Model C.I.,Distance,Prob. DDH >= 70%,"
grouped_rows <- csv_rows[5:6]
formatted_lines <- vapply(seq_len(nrow(grouped_rows)), function(row_index) {
  row_values <- grouped_rows[row_index]
  sprintf(
    "%s,%s,%.1f,%s%%,%.6f,%.2f,%.1f,%s%%,%.6f,%.2f,%.1f,%s%%,%.6f,%.2f,%.4f",
    row_values$`Query genome`,
    row_values$`Reference genome`,
    row_values$`dDDH (d0, in %)`,
    sub("\\]$", "", row_values$`C.I. (d0, in %)`),
    row_values$`Distance (d0)`,
    row_values$`Prob. DDH >= 70% (d0)`,
    row_values$`dDDH (d4, in %)`,
    sub("\\]$", "", row_values$`C.I. (d4, in %)`),
    row_values$`Distance (d4)`,
    row_values$`Prob. DDH >= 70% (d4)`,
    row_values$`dDDH (d6, in %)`,
    sub("\\]$", "", row_values$`C.I. (d6, in %)`),
    row_values$`Distance (d6)`,
    row_values$`Prob. DDH >= 70% (d6)`,
    row_values$`G+C content difference (in %)`
  )
}, character(1))
writeBin(
  charToRaw(paste0(paste(c(grouped_header_line, sub_header_line, formatted_lines), collapse = "\r\n"), "\r\n")),
  cli_args[3]
)
RSCRIPT

INGESTED_GGDC_TSV="${OUTPUT_DIR}/ingested_ggdc_filled.tsv"
Rscript "${REPO_ROOT}/02_scripts/R/ingest_ggdc_results.R" \
  --ggdc-csv-dir "${MOCK_GGDC_CSV_DIR}" \
  --manifest-in "${SWEEP_MINI_MANIFEST}" \
  --local-tsv "${SWEEP_MINI_DIR}/sweep_profiles/baseline.tsv" \
  --out-tsv "${INGESTED_GGDC_TSV}" \
  --report-json "${OUTPUT_DIR}/ingested_ggdc_report.json" \
  --require-complete

EVAL_OUT_DIR="${OUTPUT_DIR}/profile_pareto_eval"
Rscript "${REPO_ROOT}/02_scripts/R/evaluate_sweep_against_ggdc.R" \
  --ggdc-filled-tsv "${INGESTED_GGDC_TSV}" \
  --profiles-dir "${SWEEP_MINI_DIR}/sweep_profiles" \
  --out-dir "${EVAL_OUT_DIR}" \
  --cv-mode loo

SUPPLEMENT_CHECK_DIR="${OUTPUT_DIR}/supplement_panel_check"
Rscript "${REPO_ROOT}/02_scripts/R/select_benchmark_panel.R" \
  --genome-dir "${SYNTHETIC_DIR}" \
  --supplement-genome-dir "${GUARDRAIL_DIR}" \
  --skani-tsv "${SUPPLEMENT_CHECK_DIR}/results/skani.tsv" \
  --out-benchmark-dir "${SUPPLEMENT_CHECK_DIR}/benchmark" \
  --out-results-dir "${SUPPLEMENT_CHECK_DIR}/results" \
  --threads 2

Rscript - "${GGDC_BUNDLES_DIR}" "${INGESTED_GGDC_TSV}" "${EVAL_OUT_DIR}" "${SUPPLEMENT_CHECK_DIR}" <<'RSCRIPT'
library(data.table)
cli_args <- commandArgs(trailingOnly = TRUE)
bundles_dir <- cli_args[1]
ingested_tsv_path <- cli_args[2]
eval_dir <- cli_args[3]
supplement_dir <- cli_args[4]

submission_plan <- fread(file.path(bundles_dir, "ggdc_submission_plan.tsv"))
stopifnot(nrow(submission_plan) == 2L, sum(submission_plan$n_references) == 3L)
stopifnot(all(c("s2_pairs_covered", "cumulative_pairs_covered", "cumulative_pct_covered") %in% names(submission_plan)))
stopifnot(submission_plan$cumulative_pairs_covered[nrow(submission_plan)] == 3L, submission_plan$cumulative_pct_covered[nrow(submission_plan)] == 100.0)
stopifnot(file.exists(file.path(bundles_dir, "UPLOAD_CHECKLIST.md")))

job_dirs <- list.dirs(bundles_dir, full.names = TRUE, recursive = FALSE)
job_dirs <- job_dirs[grepl("^job_", basename(job_dirs))]
stopifnot(length(job_dirs) == 2L)
for (job_path in job_dirs) {
  symlink_files <- list.files(job_path, recursive = TRUE, full.names = TRUE)
  stopifnot(length(symlink_files) >= 2L)
  for (link_file in symlink_files) {
    link_target <- Sys.readlink(link_file)
    stopifnot(nzchar(link_target), !startsWith(link_target, "/"), file.exists(link_file))
  }
}

ingested_table <- fread(ingested_tsv_path)
stopifnot(nrow(ingested_table) == 6L)
stopifnot(all(is.finite(ingested_table$ggdc_d4)), all(is.finite(ingested_table$ggdc_dddh_f2)))
stopifnot(all(is.finite(ingested_table$ggdc_ci_low_f2)), all(is.finite(ingested_table$ggdc_ci_high_f2)))
stopifnot(all(ingested_table$ggdc_ci_low_f2 <= ingested_table$ggdc_ci_high_f2))
stopifnot(all(is.finite(ingested_table$ggdc_delta_gc)))
prob70_rows <- ingested_table[is.finite(ggdc_prob70_f2)]
stopifnot(
  nrow(prob70_rows) == 2L,
  all(is.finite(prob70_rows$ggdc_prob70_f1)),
  all(is.finite(prob70_rows$ggdc_prob70_f2)),
  all(is.finite(prob70_rows$ggdc_prob70_f3))
)

leaderboard_table <- fread(file.path(eval_dir, "profile_leaderboard.tsv"))
stopifnot(nrow(leaderboard_table) == 3L)
stopifnot(all(c("baseline", "word_size_28", "word_size_38") %in% leaderboard_table$profile_name))
stopifnot(all(is.finite(leaderboard_table$d4_mae)), all(is.finite(leaderboard_table$s2_d4_mae)), all(leaderboard_table$s2_n >= 1L))
stopifnot(all(is.finite(leaderboard_table$cv_f2_dddh_mae)), all(is.finite(leaderboard_table$blastn_speedup_vs_baseline)))
pareto_pdf <- file.path(eval_dir, "profile_pareto_d4.pdf")
stopifnot(file.exists(pareto_pdf), file.info(pareto_pdf)$size > 0)

supplement_inventory <- fread(file.path(supplement_dir, "results", "assembly_inventory.tsv"))
stopifnot(nrow(supplement_inventory) == 5L)
stopifnot("synthetic_low_cov_shared_island.fna" %in% supplement_inventory$fasta_filename)

cat(sprintf(
  "      GGDC bridge verified: %d star-hub jobs | %d ingested pairs (15-col prob70 + delta_gc OK) | %d leaderboard profiles | %d supplemental assemblies\n",
  nrow(submission_plan), nrow(ingested_table), nrow(leaderboard_table), nrow(supplement_inventory)
))
RSCRIPT

HUB_TEST_DIR="${OUTPUT_DIR}/dense_hubs_smoke"
HUB_TEST_GENOMES="${HUB_TEST_DIR}/genomes"
mkdir -p "${HUB_TEST_GENOMES}"
FIRST_SYNTH_FASTA="$(find "${SYNTHETIC_DIR}" -maxdepth 1 -name '*.fna' | sort | head -n 1)"
for stub_name in hub_alpha hub_beta ref_s1 ref_s2 ref_s3 ref_done; do
  cp "${FIRST_SYNTH_FASTA}" "${HUB_TEST_GENOMES}/${stub_name}.fna"
done
Rscript - "${HUB_TEST_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
})
hub_test_dir <- commandArgs(trailingOnly = TRUE)[1]
skani_edges <- data.table(
  Ref_file = c("hub_alpha.fna", "hub_alpha.fna", "hub_alpha.fna", "hub_alpha.fna", "hub_beta.fna"),
  Query_file = c("ref_done.fna", "ref_s1.fna", "ref_s2.fna", "ref_s3.fna", "ref_s2.fna"),
  ANI = c(98.50, 98.40, 95.60, 88.20, 95.10),
  Align_fraction_ref = c(80.0, 75.0, 62.0, 35.0, 58.0),
  Align_fraction_query = c(79.0, 74.0, 60.0, 33.0, 55.0)
)
fwrite(skani_edges, file.path(hub_test_dir, "mock_skani.tsv"), sep = "\t")
excluded_df <- data.table(
  pair_label = "hub_alpha_vs_ref_done",
  query_fasta = "hub_alpha.fna",
  ref_fasta = "ref_done.fna",
  ggdc_d4 = 0.0150
)
fwrite(excluded_df, file.path(hub_test_dir, "mock_excluded.tsv"), sep = "\t")
RSCRIPT
Rscript "${REPO_ROOT}/02_scripts/R/select_dense_star_hubs.R" \
  --genome-dir "${HUB_TEST_GENOMES}" \
  --skani-tsv "${HUB_TEST_DIR}/mock_skani.tsv" \
  --exclude-filled-tsv "${HUB_TEST_DIR}/mock_excluded.tsv" \
  --num-hubs 1 \
  --max-refs-per-hub 3 \
  --min-af 15 \
  --out-manifest "${HUB_TEST_DIR}/dense_hubs_manifest.tsv" \
  --out-summary-json "${HUB_TEST_DIR}/dense_hubs_summary.json"
Rscript - "${HUB_TEST_DIR}/dense_hubs_manifest.tsv" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
hub_manifest <- fread(commandArgs(trailingOnly = TRUE)[1])
stopifnot(
  nrow(hub_manifest) == 3L,
  all(c("hub_id", "stratum", "skani_ani", "skani_af_min") %in% names(hub_manifest)),
  !("ref_done.fna" %in% c(hub_manifest$query_fasta, hub_manifest$ref_fasta)),
  all(c("S1_upper_75_98_dddh", "S2_species_boundary", "S3_intragenus_distinct") %in% hub_manifest$stratum)
)
cat("      select_dense_star_hubs.R verified: 3 strata covered, excluded pair skipped\n")
RSCRIPT

echo "[10/12] Exercising unified dddh CLI wrapper (version + legacy-w11 all-vs-all + default --preset ggdc3 --calibrate + zero-R PATH)..."
MODEL_R_JSON="${REPO_ROOT}/02_scripts/R/models/ggdc3_calibrated_n56.json"
MODEL_RUST_JSON="${REPO_ROOT}/02_scripts/core_rust/assets/ggdc3_calibrated_n56.json"
if [[ "$(sha256sum "${MODEL_R_JSON}" | awk '{print $1}')" != "$(sha256sum "${MODEL_RUST_JSON}" | awk '{print $1}')" ]]; then
  echo "FAIL: Embedded Rust asset JSON drifted from 02_scripts/R/models/ggdc3_calibrated_n56.json" >&2
  exit 1
fi

"${DDDH_WRAPPER_BIN}" version > "${OUTPUT_DIR}/dddh_version.txt"
for expected_tool in dddh-core blastn skani nucmer "R:" nextflow "ggdc3-model:"; do
  if ! grep -qF "${expected_tool}" "${OUTPUT_DIR}/dddh_version.txt"; then
    echo "FAIL: 'dddh version' missing expected component '${expected_tool}'" >&2
    cat "${OUTPUT_DIR}/dddh_version.txt" >&2
    exit 1
  fi
done

"${DDDH_WRAPPER_BIN}" all-vs-all \
  --preset legacy-w11 \
  --inputs "${SYNTHETIC_DIR}" \
  --include-self \
  --ani \
  --bootstrap 100 \
  --no-cache \
  --jobs 4 \
  --out "${OUTPUT_DIR}/wrapper_ava.tsv" \
  --calibrate-model "${OUTPUT_DIR}/mock_glm_model.rds" \
  --sync-sqlite "${OUTPUT_DIR}/wrapper_cache.sqlite" \
  --parquet-out "${OUTPUT_DIR}/wrapper_cache.parquet" \
  --build-tree \
  --d4-cutoff 0.06

if find "${OUTPUT_DIR}" -maxdepth 1 -name '*.manifest.tmp.*' | grep -q .; then
  echo "FAIL: leftover temporary manifest file created by dddh wrapper" >&2
  exit 1
fi

"${DDDH_WRAPPER_BIN}" pair \
  --fasta-a "${SYNTHETIC_DIR}/synthetic_reference_genome.fna" \
  --fasta-b "${SYNTHETIC_DIR}/synthetic_95pct_extra_repeats.fna" \
  --no-cache \
  --calibrate \
  --manifest "${OUTPUT_DIR}/wrapper_ggdc3_pair.manifest.json" \
  --out "${OUTPUT_DIR}/wrapper_ggdc3_pair.tsv"

Rscript "${REPO_ROOT}/02_scripts/R/calibrate_dddh.R" \
  --mode predict \
  --local-tsv "${OUTPUT_DIR}/wrapper_ggdc3_pair.tsv" \
  --model-rds "${REPO_ROOT}/02_scripts/R/models/ggdc3_calibrated_n56.rds" \
  --out-tsv "${OUTPUT_DIR}/wrapper_ggdc3_pair_r_parity.tsv"

"${DDDH_WRAPPER_BIN}" pair \
  --fasta-a "${SYNTHETIC_DIR}/synthetic_reference_genome.fna" \
  --fasta-b "${SYNTHETIC_DIR}/synthetic_95pct_extra_repeats.fna" \
  --word-size 28 \
  --no-cache \
  --manifest "${OUTPUT_DIR}/wrapper_ggdc3_override.manifest.json" \
  --out "${OUTPUT_DIR}/wrapper_ggdc3_override.tsv"

# Zero-R execution test (Bioconda runtime minimal PATH: dddh + dddh-core + blastn + makeblastdb + skani + core POSIX utils, zero Rscript)
ZERO_R_BIN_DIR="${OUTPUT_DIR}/zero_r_bin"
rm -rf "${ZERO_R_BIN_DIR}"
mkdir -p "${ZERO_R_BIN_DIR}"
cp "${DDDH_WRAPPER_BIN}" "${ZERO_R_BIN_DIR}/dddh"
chmod 0755 "${ZERO_R_BIN_DIR}/dddh"
ln -sf "${DDDH_BIN}" "${ZERO_R_BIN_DIR}/dddh-core"
ln -sf "$(command -v blastn)" "${ZERO_R_BIN_DIR}/blastn"
ln -sf "$(command -v makeblastdb)" "${ZERO_R_BIN_DIR}/makeblastdb"
ln -sf "$(command -v skani)" "${ZERO_R_BIN_DIR}/skani"
for posix_tool in bash sh env dirname basename readlink head grep tr sed awk rm cat mkdir cp uname; do
  resolved_posix="$(command -v "${posix_tool}" || true)"
  if [[ -n "${resolved_posix}" ]]; then
    ln -sf "${resolved_posix}" "${ZERO_R_BIN_DIR}/${posix_tool}"
  fi
done

"${ZERO_R_BIN_DIR}/env" PATH="${ZERO_R_BIN_DIR}" DDDH_SHARE_DIR="/nonexistent_share_dir" "${ZERO_R_BIN_DIR}/bash" -c '
  set -euo pipefail
  if command -v Rscript >/dev/null 2>&1; then
    echo "FAIL: Rscript leaked into restricted zero-R PATH" >&2
    exit 1
  fi
  dddh version > "'"${OUTPUT_DIR}"'/zero_r_version.txt"
  grep -qF "not installed (optional)" "'"${OUTPUT_DIR}"'/zero_r_version.txt"
  grep -qF "standalone zero-R mode" "'"${OUTPUT_DIR}"'/zero_r_version.txt"
  dddh pair \
    --fasta-a "'"${SYNTHETIC_DIR}"'/synthetic_reference_genome.fna" \
    --fasta-b "'"${SYNTHETIC_DIR}"'/synthetic_95pct_extra_repeats.fna" \
    --calibrate \
    --no-cache \
    --out "'"${OUTPUT_DIR}"'/zero_r_pair.tsv"
'

Rscript - "${OUTPUT_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(DBI)
  library(RSQLite)
  library(arrow)
  library(ape)
  library(jsonlite)
})

output_dir <- commandArgs(trailingOnly = TRUE)[1]
wrapper_tsv <- fread(file.path(output_dir, "wrapper_ava.tsv"))
wrapper_calibrated <- fread(file.path(output_dir, "wrapper_ava_calibrated.tsv"))
wrapper_matrix_file <- file.path(output_dir, "wrapper_ava_d4_matrix.tsv")
wrapper_tree_file <- file.path(output_dir, "wrapper_ava_fastme_tree.nwk")
wrapper_clusters <- fread(file.path(output_dir, "wrapper_ava_d4_clusters.tsv"))
wrapper_parquet <- arrow::read_parquet(file.path(output_dir, "wrapper_cache.parquet"))
ggdc3_pair_cal <- fread(file.path(output_dir, "wrapper_ggdc3_pair.tsv"))
ggdc3_pair_r_cal <- fread(file.path(output_dir, "wrapper_ggdc3_pair_r_parity.tsv"))
zero_r_pair_cal <- fread(file.path(output_dir, "zero_r_pair.tsv"))
default_manifest <- fromJSON(file.path(output_dir, "wrapper_ggdc3_pair.manifest.json"))
override_manifest <- fromJSON(file.path(output_dir, "wrapper_ggdc3_override.manifest.json"))

stopifnot(
  nrow(wrapper_tsv) == 10L,
  all(c("skani_ani", "d4_boot_low", "d4_boot_high", "d4_boot_sd") %in% names(wrapper_tsv)),
  all(is.finite(wrapper_tsv$d4_boot_low)),
  all(wrapper_tsv$d4_boot_low <= wrapper_tsv$d4 & wrapper_tsv$d4 <= wrapper_tsv$d4_boot_high)
)
stopifnot(
  nrow(wrapper_calibrated) == 10L,
  all(c(
    "dddh_f1_ci_low", "dddh_f1_ci_high", "prob_dddh_ge_70_f1",
    "dddh_f2_ci_low", "dddh_f2_ci_high", "prob_dddh_ge_70_f2",
    "dddh_f3_ci_low", "dddh_f3_ci_high", "prob_dddh_ge_70_f3",
    "borderline_70_flag"
  ) %in% names(wrapper_calibrated)),
  all(is.finite(wrapper_calibrated$dddh_f2_pct)),
  all(is.finite(wrapper_calibrated$prob_dddh_ge_70_f1)),
  all(is.finite(wrapper_calibrated$prob_dddh_ge_70_f2)),
  all(is.finite(wrapper_calibrated$prob_dddh_ge_70_f3)),
  all(wrapper_calibrated$calibration_status == "EMPIRICAL_BENCHMARK_FIT")
)
self_rows <- wrapper_calibrated[query_label == ref_label | d4 <= 0]
stopifnot(
  nrow(self_rows) == 5L,
  all(abs(self_rows$dddh_f2_pct - 100.0) < 1e-6),
  all(abs(self_rows$prob_dddh_ge_70_f2 - 100.0) < 1e-6)
)
nonself_rows <- wrapper_calibrated[d4 > 0 & d4 < 1]
stopifnot(all(nonself_rows$dddh_f2_pct > 0 & nonself_rows$dddh_f2_pct < 100))

parity_numeric_cols <- c(
  "dddh_f1_pct", "dddh_f1_ci_low", "dddh_f1_ci_high", "prob_dddh_ge_70_f1",
  "dddh_f2_pct", "dddh_f2_ci_low", "dddh_f2_ci_high", "prob_dddh_ge_70_f2",
  "dddh_f3_pct", "dddh_f3_ci_low", "dddh_f3_ci_high", "prob_dddh_ge_70_f3"
)
for (parity_col in parity_numeric_cols) {
  stopifnot(abs(ggdc3_pair_cal[[parity_col]][1] - ggdc3_pair_r_cal[[parity_col]][1]) < 0.001)
  stopifnot(abs(zero_r_pair_cal[[parity_col]][1] - ggdc3_pair_cal[[parity_col]][1]) == 0.0)
}

stopifnot(
  default_manifest$parameters$word_size == 38L,
  default_manifest$parameters$hsp_len_metric == "aln_len",
  default_manifest$parameters$trim_mode == "btop_query_only",
  isTRUE(default_manifest$parameters$calibrated),
  default_manifest$parameters$calibration_status == "GGDC3_VALIDATED_N56",
  override_manifest$parameters$word_size == 28L,
  override_manifest$parameters$hsp_len_metric == "aln_len",
  nrow(ggdc3_pair_cal) == 1L,
  ggdc3_pair_cal$calibration_status[1] == "GGDC3_VALIDATED_N56",
  all(is.finite(c(
    ggdc3_pair_cal$dddh_f1_pct[1], ggdc3_pair_cal$dddh_f1_ci_low[1], ggdc3_pair_cal$dddh_f1_ci_high[1], ggdc3_pair_cal$prob_dddh_ge_70_f1[1],
    ggdc3_pair_cal$dddh_f2_pct[1], ggdc3_pair_cal$dddh_f2_ci_low[1], ggdc3_pair_cal$dddh_f2_ci_high[1], ggdc3_pair_cal$prob_dddh_ge_70_f2[1],
    ggdc3_pair_cal$dddh_f3_pct[1], ggdc3_pair_cal$dddh_f3_ci_low[1], ggdc3_pair_cal$dddh_f3_ci_high[1], ggdc3_pair_cal$prob_dddh_ge_70_f3[1]
  ))),
  is.logical(ggdc3_pair_cal$borderline_70_flag[1]),
  (ggdc3_pair_cal$dddh_f2_ci_high[1] - ggdc3_pair_cal$dddh_f2_ci_low[1]) >= 2.0,
  (ggdc3_pair_cal$dddh_f2_ci_high[1] - ggdc3_pair_cal$dddh_f2_ci_low[1]) <= 10.0
)

stopifnot(file.exists(wrapper_matrix_file), file.exists(wrapper_tree_file))
parsed_tree <- ape::read.tree(wrapper_tree_file)
stopifnot(length(parsed_tree$tip.label) == 4L, nrow(wrapper_clusters) == 4L)
stopifnot(nrow(wrapper_parquet) == 6L)

sqlite_connection <- dbConnect(SQLite(), file.path(output_dir, "wrapper_cache.sqlite"))
on.exit(dbDisconnect(sqlite_connection), add = TRUE)
sqlite_pairs <- dbGetQuery(sqlite_connection, "SELECT COUNT(*) AS row_count FROM pair_distances")$row_count[1]
sqlite_runs <- dbGetQuery(sqlite_connection, "SELECT COUNT(*) AS row_count FROM runs")$row_count[1]
sqlite_genomes <- dbGetQuery(sqlite_connection, "SELECT COUNT(*) AS row_count FROM genomes")$row_count[1]
stopifnot(sqlite_pairs == 6L, sqlite_runs == 1L, sqlite_genomes == 3L)

cat(sprintf(
  "      Unified dddh CLI verified: preset=ggdc3 (w=%d, %s, %s, native zero-R) CI=%.2f%% [%.2f-%.2f%%] | SQLite (pairs=%d, runs=%d) | FastME (%d tips)\n",
  default_manifest$parameters$word_size,
  default_manifest$parameters$hsp_len_metric,
  default_manifest$parameters$trim_mode,
  ggdc3_pair_cal$dddh_f2_pct[1],
  ggdc3_pair_cal$dddh_f2_ci_low[1],
  ggdc3_pair_cal$dddh_f2_ci_high[1],
  sqlite_pairs, sqlite_runs, length(parsed_tree$tip.label)
))
RSCRIPT

Rscript - "${OUTPUT_DIR}/mock_scaling.tsv" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
mock_tsv_path <- commandArgs(trailingOnly = TRUE)[1]
mock_sizes <- c(2L, 16L, 64L, 128L)
mock_tracks <- c(
  "microbacterium_prefiltered",
  "microbacterium_unprefiltered",
  "streptomyces_prefiltered",
  "streptomyces_unprefiltered"
)
mock_grid <- CJ(track = mock_tracks, n_genomes = mock_sizes)
mock_grid[, mean_genome_mb := ifelse(grepl("^micro", track), 3.5, 8.3)]
mock_grid[, total_pairs := (n_genomes * (n_genomes - 1L)) %/% 2L]
mock_grid[, ok_pairs := ifelse(grepl("_prefiltered$", track), pmax(1L, total_pairs %/% 5L), total_pairs)]
mock_grid[, prefiltered_pairs := total_pairs - ok_pairs]
mock_grid[, pass_rate_pct := 100.0 * ok_pairs / total_pairs]
mock_grid[, wall_clock_sec := ifelse(grepl("^micro", track), 1.5, 5.0) * (n_genomes / 2)^ifelse(grepl("_prefiltered$", track), 1.3, 1.9)]
mock_grid[, peak_rss_mb := 150.0 + n_genomes * 10.0]
mock_grid[, cpu_pct := 1500.0]
mock_grid[, fasta_qc_ms := n_genomes * 40.0]
mock_grid[, skani_ms := n_genomes * 15.0]
mock_grid[, makedb_ms := n_genomes * 6.0]
mock_grid[, align_ms_sum := wall_clock_sec * 15000.0]
mock_grid[, hsp_trim_ms_sum := align_ms_sum * 0.008]
mock_grid[, bootstrap_ms_sum := 10.0]
mock_grid[, sec_per_total_pair := wall_clock_sec / total_pairs]
mock_grid[, sec_per_ok_pair := wall_clock_sec / ok_pairs]
mock_grid[, rust_overhead_pct := 100.0 * (hsp_trim_ms_sum + bootstrap_ms_sum) / align_ms_sum]
fwrite(mock_grid, mock_tsv_path, sep = "\t")
RSCRIPT

Rscript "${REPO_ROOT}/02_scripts/R/plot_scaling_benchmark.R" \
  --input-tsv "${OUTPUT_DIR}/mock_scaling.tsv" \
  --out-pdf "${OUTPUT_DIR}/mock_scaling.pdf" \
  --out-png "${OUTPUT_DIR}/mock_scaling.png"

if [[ ! -s "${OUTPUT_DIR}/mock_scaling.pdf" || ! -s "${OUTPUT_DIR}/mock_scaling.png" ]]; then
  echo "FAIL: plot_scaling_benchmark.R smoke test failed to emit non-empty PDF/PNG" >&2
  exit 1
fi

echo "[11/12] Testing evaluate_external_holdout.R out-of-sample scorer & leakage guard..."
MOCK_HOLDOUT_DIR="${OUTPUT_DIR}/mock_holdout_eval"
MOCK_HOLDOUT_CSVS="${MOCK_HOLDOUT_DIR}/ggdc_csvs"
MOCK_HOLDOUT_RESULTS="${MOCK_HOLDOUT_DIR}/eval_out"
mkdir -p "${MOCK_HOLDOUT_CSVS}" "${MOCK_HOLDOUT_RESULTS}"

MOCK_HOLDOUT_MANIFEST="${MOCK_HOLDOUT_DIR}/holdout_manifest.tsv"
MOCK_TRAIN_DISJOINT="${MOCK_HOLDOUT_DIR}/train_disjoint.tsv"
MOCK_TRAIN_OVERLAP="${MOCK_HOLDOUT_DIR}/train_overlap.tsv"
MOCK_HOLDOUT_LOCAL="${MOCK_HOLDOUT_DIR}/holdout_local.tsv"

Rscript - "${MOCK_HOLDOUT_MANIFEST}" "${MOCK_TRAIN_DISJOINT}" "${MOCK_TRAIN_OVERLAP}" "${MOCK_HOLDOUT_LOCAL}" "${MOCK_HOLDOUT_CSVS}/mock_holdout_ggdc.csv" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
cli_args <- commandArgs(trailingOnly = TRUE)

holdout_manifest_table <- data.table(
  fasta_a = c("01_data/mock/hub_ext.fna", "01_data/mock/hub_ext.fna", "01_data/mock/hub_ext.fna"),
  fasta_b = c("01_data/mock/ref_low.fna", "01_data/mock/ref_mid.fna", "01_data/mock/ref_high.fna"),
  hub_id = c("mock_hub_01", "mock_hub_01", "mock_hub_01"),
  stratum = c("S3_intragenus_distinct", "S2_species_boundary", "S1_upper_consortia")
)
fwrite(holdout_manifest_table, cli_args[1], sep = "\t")

fwrite(data.table(
  fasta_a = "01_data/mock/train_only_a.fna",
  fasta_b = "01_data/mock/train_only_b.fna",
  stratum = "S2_species_boundary"
), cli_args[2], sep = "\t")

fwrite(data.table(
  fasta_a = "01_data/mock/hub_ext.fna",
  fasta_b = "01_data/mock/ref_mid.fna",
  stratum = "S2_species_boundary"
), cli_args[3], sep = "\t")

local_predictions_table <- data.table(
  query_label = c("hub_ext", "hub_ext", "hub_ext"),
  ref_label = c("ref_low", "ref_mid", "ref_high"),
  d0 = c(0.4100, 0.1650, 0.0550),
  d4 = c(0.1450, 0.0338, 0.0110),
  d6 = c(0.4600, 0.2100, 0.0680),
  dddh_f1_pct = c(37.5, 73.1, 93.8),
  dddh_f1_ci_low = c(34.1, 69.2, 91.5),
  dddh_f1_ci_high = c(40.9, 76.7, 95.6),
  prob_dddh_ge_70_f1 = c(1.2, 78.4, 99.8),
  dddh_f2_pct = c(29.8, 71.4, 90.6),
  dddh_f2_ci_low = c(27.2, 68.4, 88.2),
  dddh_f2_ci_high = c(32.5, 74.3, 92.7),
  prob_dddh_ge_70_f2 = c(0.1, 82.1, 99.9),
  dddh_f3_pct = c(35.0, 72.5, 93.1),
  dddh_f3_ci_low = c(32.0, 69.1, 90.9),
  dddh_f3_ci_high = c(38.1, 75.6, 94.9),
  prob_dddh_ge_70_f3 = c(0.4, 79.5, 99.7),
  calibration_status = c("GGDC3_VALIDATED_N56", "GGDC3_VALIDATED_N56", "GGDC3_VALIDATED_N56")
)
fwrite(local_predictions_table, cli_args[4], sep = "\t")

grouped_header <- ",,Formula 1,,,,Formula 2,,,,Formula 3,,,,G+C difference"
sub_header <- "Query genome,Reference genome,DDH,Model C.I.,Distance,Prob. DDH >= 70%,DDH,Model C.I.,Distance,Prob. DDH >= 70%,DDH,Model C.I.,Distance,Prob. DDH >= 70%,"
csv_lines <- c(
  "hub_ext.fna,ref_low.fna,37.8,[34.4 - 41.2%],0.4120,1.50,29.5,[27.0 - 32.1%],0.1460,0.08,35.4,[32.4 - 38.5%],0.4630,0.35,0.22",
  "hub_ext.fna,ref_mid.fna,73.5,[69.6 - 77.1%],0.1640,80.10,71.2,[68.2 - 74.1%],0.0340,81.40,72.8,[69.4 - 75.9%],0.2090,80.20,0.11",
  "hub_ext.fna,ref_high.fna,94.0,[91.7 - 95.8%],0.0545,99.90,90.8,[88.4 - 92.9%],0.0109,99.95,93.4,[91.2 - 95.2%],0.0675,99.80,0.05"
)
writeLines(c(grouped_header, sub_header, csv_lines), cli_args[5])
RSCRIPT

Rscript "${REPO_ROOT}/02_scripts/R/evaluate_external_holdout.R" \
  --ggdc-csv-dir "${MOCK_HOLDOUT_CSVS}" \
  --manifest-in "${MOCK_HOLDOUT_MANIFEST}" \
  --local-tsv "${MOCK_HOLDOUT_LOCAL}" \
  --train-manifest "${MOCK_TRAIN_DISJOINT}" \
  --out-dir "${MOCK_HOLDOUT_RESULTS}"

Rscript - "${MOCK_HOLDOUT_RESULTS}/holdout_evaluation_summary.json" "${MOCK_HOLDOUT_RESULTS}/holdout_evaluation_report.md" <<'RSCRIPT'
suppressPackageStartupMessages(library(jsonlite))
cli_args <- commandArgs(trailingOnly = TRUE)
summary_object <- fromJSON(cli_args[1])
stopifnot(
  file.exists(cli_args[2]),
  summary_object$training_overlap_pairs == 0L,
  summary_object$isolate_overlap_pairs == 0L,
  isFALSE(summary_object$refit_performed),
  summary_object$matched_pairs == 3L,
  summary_object$species_boundary_60_to_80_pairs == 1L,
  summary_object$overall$cutoff_70$concordance == 1.0,
  summary_object$overall$model_ci$f2$empirical_coverage_pct == 100.0
)
RSCRIPT

if Rscript "${REPO_ROOT}/02_scripts/R/evaluate_external_holdout.R" \
  --ggdc-csv-dir "${MOCK_HOLDOUT_CSVS}" \
  --manifest-in "${MOCK_HOLDOUT_MANIFEST}" \
  --local-tsv "${MOCK_HOLDOUT_LOCAL}" \
  --train-manifest "${MOCK_TRAIN_OVERLAP}" \
  --out-dir "${MOCK_HOLDOUT_DIR}/eval_leak_check" >/dev/null 2>&1; then
  echo "FAIL: evaluate_external_holdout.R should reject overlapping training manifest pairs" >&2
  exit 1
fi
echo "      evaluate_external_holdout.R verified: 0 training overlap, zero refit, leakage guard active"

echo "[12/12] Testing plot_ggdc_validation.R, plot_scaling_benchmark.R (--ram-comparison-tsv), and plot_cohort_case_studies.R..."
MOCK_LEADERBOARD_TSV="${MOCK_HOLDOUT_DIR}/mock_leaderboard.tsv"
MOCK_RAM_COMP_TSV="${MOCK_HOLDOUT_DIR}/mock_ram_comp.tsv"
MOCK_COHORT_DIR="${MOCK_HOLDOUT_DIR}/mock_cohort_fig3"
mkdir -p "${MOCK_COHORT_DIR}"
Rscript - "${MOCK_LEADERBOARD_TSV}" "${MOCK_RAM_COMP_TSV}" "${MOCK_COHORT_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})
cli_args <- commandArgs(trailingOnly = TRUE)
leaderboard_table <- data.table(
  profile_name = c("w38_btop_query_only_aln_len_dust_no", "w46_btop_exact_aln_len_dust_no", "engine_nucmer"),
  wall_clock_ms = c(57349, 45629, 211985),
  d4_mae = c(0.000355, 0.002166, 0.012376),
  is_pareto_optimal_d4 = c(TRUE, TRUE, FALSE)
)
fwrite(leaderboard_table, cli_args[1], sep = "\t")
ram_comparison_table <- data.table(
  track = c("microbacterium_prefiltered", "microbacterium_prefiltered", "streptomyces_prefiltered", "streptomyces_prefiltered"),
  n_genomes = c(64L, 128L, 64L, 128L),
  peak_rss_before_mb = c(790.0, 1430.0, 790.0, 1430.0),
  peak_rss_after_mb = c(260.0, 430.0, 560.0, 580.0),
  rss_reduction_pct = c(67.09, 69.93, 29.11, 59.44)
)
fwrite(ram_comparison_table, cli_args[2], sep = "\t")

cohort_dir <- cli_args[3]
mock_fma_hits <- data.table(
  partner = c("GCF_014192415.1", "GCF_000000015.1", "GCF_000000025.1"),
  organism_name = c("Microbacterium proteolyticum", "Microbacterium enclense", "Microbacterium luticellae"),
  strain = c("CECT 8356", "NIO-1002", "YY-01"),
  status = c("OK", "OK", "PREFILTERED_BELOW_AF_CUTOFF"),
  dddh_f2_pct = c(44.70, 31.10, NA_real_),
  dddh_f2_ci_low = c(42.05, 28.60, NA_real_),
  dddh_f2_ci_high = c(47.38, 33.70, NA_real_),
  skani_ani = c(91.4, 86.2, 82.1),
  skani_af_query = c(52.0, 31.0, 1.8),
  skani_af_ref = c(50.0, 29.0, 1.5)
)
fwrite(mock_fma_hits, file.path(cohort_dir, "fma12_top_hits.tsv"), sep = "\t")

write_json(
  list(summary = list(unique_genomes = 10L, pairs_evaluated = 45L, prefiltered_pairs = 40L, total_elapsed_ms = 12000L)),
  file.path(cohort_dir, "microbacterium_manifest.json"),
  auto_unbox = TRUE
)
mock_strep_clusters <- data.table(
  genome = c("GCF_1", "P100", "P5369", "P12468", "P200"),
  cluster_id = c(1L, 1L, 2L, 2L, 3L),
  source_group = c("ncbi_ref", "streptomyces_isolate_fasta", "streptomyces_isolate_fasta", "streptomyces_isolate_fasta", "streptomyces_isolate_fasta")
)
fwrite(mock_strep_clusters, file.path(cohort_dir, "strep_clusters.tsv"), sep = "\t")
write_json(
  list(summary = list(unique_genomes = 5L, pairs_evaluated = 10L, prefiltered_pairs = 7L, total_elapsed_ms = 8000L)),
  file.path(cohort_dir, "streptomyces_manifest.json"),
  auto_unbox = TRUE
)
mock_boundary <- data.table(
  query_label = "P12468",
  ref_label = "P5369",
  dddh_f2_pct = 71.46,
  dddh_f2_ci_low = 68.22,
  dddh_f2_ci_high = 74.49
)
fwrite(mock_boundary, file.path(cohort_dir, "boundary.tsv"), sep = "\t")
mock_skani <- data.table(
  ANI = c(83.5, 92.1, 98.4, 99.8),
  Align_fraction_ref = c(18.0, 55.0, 2.1, 1.0),
  Align_fraction_query = c(16.0, 54.0, 2.0, 1.0)
)
fwrite(mock_skani, file.path(cohort_dir, "skani_all.tsv"), sep = "\t")
mock_n56 <- data.table(
  query_fasta = c("genome_a.fna", "GCA_003243975.1.fna"),
  ref_fasta = c("genome_b.fna", "GCA_003244105.1.fna"),
  ggdc_dddh_f2 = c(74.2, 56.3),
  local_mean_cov = c(0.68, 0.0155),
  panel_skani_ani = c(96.9, 100.0),
  panel_skani_af_min = c(65.0, 1.0)
)
fwrite(mock_n56, file.path(cohort_dir, "n56_bench.tsv"), sep = "\t")
RSCRIPT

Rscript "${REPO_ROOT}/02_scripts/R/plot_ggdc_validation.R" \
  --train-local-tsv "${MOCK_HOLDOUT_LOCAL}" \
  --train-bench-tsv "${MOCK_HOLDOUT_RESULTS}/holdout_ingested_ggdc.tsv" \
  --leaderboard-tsv "${MOCK_LEADERBOARD_TSV}" \
  --out-pdf "${MOCK_HOLDOUT_DIR}/mock_validation.pdf" \
  --out-png "${MOCK_HOLDOUT_DIR}/mock_validation.png"

Rscript "${REPO_ROOT}/02_scripts/R/plot_ggdc_validation.R" \
  --train-local-tsv "${MOCK_HOLDOUT_LOCAL}" \
  --train-bench-tsv "${MOCK_HOLDOUT_RESULTS}/holdout_ingested_ggdc.tsv" \
  --leaderboard-tsv "${MOCK_LEADERBOARD_TSV}" \
  --holdout-pairs-tsv "${MOCK_HOLDOUT_RESULTS}/holdout_pair_comparison.tsv" \
  --out-pdf "${MOCK_HOLDOUT_DIR}/mock_validation_holdout.pdf" \
  --out-png "${MOCK_HOLDOUT_DIR}/mock_validation_holdout.png"

Rscript "${REPO_ROOT}/02_scripts/R/plot_scaling_benchmark.R" \
  --input-tsv "${OUTPUT_DIR}/mock_scaling.tsv" \
  --ram-comparison-tsv "${MOCK_RAM_COMP_TSV}" \
  --out-pdf "${OUTPUT_DIR}/mock_scaling_ram.pdf" \
  --out-png "${OUTPUT_DIR}/mock_scaling_ram.png"

Rscript "${REPO_ROOT}/02_scripts/R/plot_cohort_case_studies.R" \
  --fma12-hits-tsv "${MOCK_COHORT_DIR}/fma12_top_hits.tsv" \
  --microbacterium-manifest-json "${MOCK_COHORT_DIR}/microbacterium_manifest.json" \
  --streptomyces-clusters-tsv "${MOCK_COHORT_DIR}/strep_clusters.tsv" \
  --streptomyces-manifest-json "${MOCK_COHORT_DIR}/streptomyces_manifest.json" \
  --boundary-candidates-tsv "${MOCK_COHORT_DIR}/boundary.tsv" \
  --skani-all-tsv "${MOCK_COHORT_DIR}/skani_all.tsv" \
  --n56-bench-tsv "${MOCK_COHORT_DIR}/n56_bench.tsv" \
  --holdout-bench-tsv "" \
  --out-pdf "${MOCK_COHORT_DIR}/mock_cohort_case_studies.pdf" \
  --out-png "${MOCK_COHORT_DIR}/mock_cohort_case_studies.png"

for figure_artifact in \
  "${MOCK_HOLDOUT_DIR}/mock_validation.pdf" \
  "${MOCK_HOLDOUT_DIR}/mock_validation.png" \
  "${MOCK_HOLDOUT_DIR}/mock_validation_holdout.pdf" \
  "${MOCK_HOLDOUT_DIR}/mock_validation_holdout.png" \
  "${OUTPUT_DIR}/mock_scaling_ram.pdf" \
  "${OUTPUT_DIR}/mock_scaling_ram.png" \
  "${MOCK_COHORT_DIR}/mock_cohort_case_studies.pdf" \
  "${MOCK_COHORT_DIR}/mock_cohort_case_studies.png"; do
  if [[ ! -s "${figure_artifact}" ]]; then
    echo "FAIL: Missing or empty smoke figure artifact: ${figure_artifact}" >&2
    exit 1
  fi
done
echo "      plot_ggdc_validation.R, plot_scaling_benchmark.R, and plot_cohort_case_studies.R verified"

echo "=== SMOKE TEST SUITE SUCCEEDED ==="
