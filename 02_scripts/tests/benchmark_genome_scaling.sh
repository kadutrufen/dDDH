#!/usr/bin/env bash
set -euo pipefail

# benchmark_genome_scaling.sh — Resumable empirical 2 -> 4 -> 8 -> 16 -> 32 -> 64 -> 128
# all-vs-all scaling benchmark across Microbacterium (~3.5 Mb) and Streptomyces (~8.3-8.5 Mb)
# prefiltered & unprefiltered tracks, plus parallel makeblastdb staging speedup checks.

RESUME_MODE=0
WORKER_JOBS=18
THREADS_PER_BLAST=1
SIZE_CSV="2,4,8,16,32,64,128"
TRACK_CSV="microbacterium_prefiltered,microbacterium_unprefiltered,streptomyces_prefiltered,streptomyces_unprefiltered"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --resume)
      RESUME_MODE=1
      shift
      ;;
    --jobs)
      WORKER_JOBS="$2"
      shift 2
      ;;
    --threads-per-blast)
      THREADS_PER_BLAST="$2"
      shift 2
      ;;
    --sizes)
      SIZE_CSV="$2"
      shift 2
      ;;
    --tracks)
      TRACK_CSV="$2"
      shift 2
      ;;
    -h|--help)
      echo "Usage: bash 02_scripts/tests/benchmark_genome_scaling.sh [--resume] [--jobs 18] [--threads-per-blast 1] [--sizes 2,4,8,16,32,64,128] [--tracks track1,track2,...]"
      exit 0
      ;;
    *)
      echo "ERROR: Unknown option '$1'" >&2
      exit 1
      ;;
  esac
done

TOTAL_THREAD_BUDGET="$((WORKER_JOBS * THREADS_PER_BLAST))"
if [[ "${WORKER_JOBS}" -lt 1 || "${THREADS_PER_BLAST}" -lt 1 ]]; then
  echo "ERROR: --jobs and --threads-per-blast must be >= 1" >&2
  exit 1
fi
if [[ "${TOTAL_THREAD_BUDGET}" -gt 20 ]]; then
  echo "ERROR: Compute guardrail violated: jobs (${WORKER_JOBS}) * threads (${THREADS_PER_BLAST}) = ${TOTAL_THREAD_BUDGET} > 20 cores" >&2
  exit 1
fi

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "${REPO_ROOT}"

DDDH_WRAPPER_BIN="$(command -v dddh 2>/dev/null || echo "${REPO_ROOT}/02_scripts/cli/dddh")"
DDDH_CORE_BIN="$(command -v dddh-core 2>/dev/null || echo "${REPO_ROOT}/02_scripts/core_rust/target/release/dddh-core")"
if [[ ! -x "${DDDH_WRAPPER_BIN}" || ! -x "${DDDH_CORE_BIN}" ]]; then
  echo "ERROR: Missing executable dddh (${DDDH_WRAPPER_BIN}) or dddh-core (${DDDH_CORE_BIN})" >&2
  exit 1
fi
for required_tool in Rscript blastn makeblastdb skani; do
  if ! command -v "${required_tool}" >/dev/null 2>&1; then
    echo "ERROR: Required tool '${required_tool}' not found on PATH (run inside mamba run -n dddh)" >&2
    exit 1
  fi
done
if [[ ! -x /usr/bin/time ]]; then
  echo "ERROR: /usr/bin/time is required for peak RSS and CPU percentage capture" >&2
  exit 1
fi

BENCH_OUT_DIR="${REPO_ROOT}/04_results/benchmarks"
LADDER_DIR="${BENCH_OUT_DIR}/ladders"
BENCH_SCRATCH_DIR="${BENCH_OUT_DIR}/.tmp_scratch"
SCALING_TSV="${BENCH_OUT_DIR}/genome_scaling_2_to_128.tsv"
STAGING_TSV="${BENCH_OUT_DIR}/parallel_staging_speedup.tsv"
SUMMARY_JSON="${BENCH_OUT_DIR}/genome_scaling_summary.json"
LADDER_AUDIT_JSON="${LADDER_DIR}/ladder_audit.json"
MICROBACT_LADDER_128="${LADDER_DIR}/microbacterium_ladder_128.txt"
STREPTOMYCES_LADDER_128="${LADDER_DIR}/streptomyces_ladder_128.txt"
MICROBACT_INPUTS="${REPO_ROOT}/04_results/cohorts/microbacterium/input_genomes.txt"
SKANI_ALL_TSV="${REPO_ROOT}/04_results/cohorts/skani_all_895_genomes.tsv"

mkdir -p "${BENCH_OUT_DIR}" "${LADDER_DIR}"
cleanup_benchmark_scratch() {
  rm -rf "${BENCH_SCRATCH_DIR}"
}
trap cleanup_benchmark_scratch EXIT

LADDERS_READY=0
if [[ "${RESUME_MODE}" -eq 1 && -s "${MICROBACT_LADDER_128}" && -s "${STREPTOMYCES_LADDER_128}" && -s "${LADDER_AUDIT_JSON}" ]]; then
  MICROBACT_LINES="$(wc -l < "${MICROBACT_LADDER_128}")"
  STREPTO_LINES="$(wc -l < "${STREPTOMYCES_LADDER_128}")"
  if [[ "${MICROBACT_LINES}" -eq 128 && "${STREPTO_LINES}" -eq 128 ]]; then
    LADDERS_READY=1
  fi
fi

if [[ "${LADDERS_READY}" -eq 0 ]]; then
  echo "=== [1/4] Building deterministic nested 128-genome ladders (Microbacterium & Streptomyces) ==="
  rm -rf "${BENCH_SCRATCH_DIR}"
  mkdir -p "${BENCH_SCRATCH_DIR}"

  CANDIDATES_LIST="${BENCH_SCRATCH_DIR}/all_bacterial_candidates.txt"
  find 01_data/bacterial_genomes -maxdepth 1 -type f \( -name '*.fa' -o -name '*.fna' -o -name '*.fasta' \) | sort > "${CANDIDATES_LIST}"

  PROBE_FASTA="${BENCH_SCRATCH_DIR}/probe_query.fna"
  {
    echo ">probe_contig"
    echo "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"
    echo "TGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCAATTGCA"
  } > "${PROBE_FASTA}"

  TMPDIR="${BENCH_SCRATCH_DIR}" "${DDDH_CORE_BIN}" query \
    --query "${PROBE_FASTA}" \
    --targets "${CANDIDATES_LIST}" \
    --prefilter-ani 99.0 \
    --prefilter-af 99.0 \
    --no-cache \
    --jobs "${WORKER_JOBS}" \
    --out "${BENCH_SCRATCH_DIR}/probe_out.tsv" \
    --manifest "${BENCH_SCRATCH_DIR}/probe_manifest.json" >/dev/null

  Rscript - "${BENCH_SCRATCH_DIR}/probe_manifest.json" "${MICROBACT_INPUTS}" "${SKANI_ALL_TSV}" "${LADDER_DIR}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

cli_args <- commandArgs(trailingOnly = TRUE)
probe_manifest_path <- cli_args[1]
microbact_inputs_path <- cli_args[2]
skani_all_path <- cli_args[3]
ladder_output_dir <- cli_args[4]

probe_manifest <- fromJSON(probe_manifest_path)
genome_catalog <- as.data.table(probe_manifest$genomes)
genome_catalog <- genome_catalog[label != "probe_query"]
genome_catalog[, file_path := sub("^\\./", "", input_path)]
genome_catalog[, filename := basename(file_path)]
genome_catalog[, first_header := vapply(
  file_path,
  function(fasta_file) readLines(fasta_file, n = 1L, warn = FALSE)[1L],
  character(1)
)]

skani_edges <- fread(skani_all_path)
skani_edges[, ref_base := basename(Ref_file)]
skani_edges[, qry_base := basename(Query_file)]
skani_edges[, min_af := pmin(Align_fraction_ref, Align_fraction_query)]

# --- Track A/B: Microbacterium nested 128-genome ladder ---
microbact_raw_paths <- sort(sub("^\\./", "", trimws(readLines(microbact_inputs_path, warn = FALSE))))
microbact_raw_paths <- microbact_raw_paths[nzchar(microbact_raw_paths)]
microbact_pool <- genome_catalog[file_path %in% microbact_raw_paths]
setorder(microbact_pool, file_path)
microbact_dedup <- microbact_pool[!duplicated(genome_sha256)]
if (nrow(microbact_dedup) < 128L) {
  stop(sprintf("Microbacterium pool has only %d unique genome_sha256 entries (< 128)", nrow(microbact_dedup)))
}

seed_microbact <- "microbacterium_fma12.contigs.fna"
if (!(seed_microbact %in% microbact_dedup$filename)) {
  stop("Missing microbacterium_fma12.contigs.fna in Microbacterium pool")
}
fma_neighbors <- skani_edges[
  ANI >= 80.0 & min_af >= 5.0 &
    ((ref_base == seed_microbact & qry_base %in% microbact_dedup$filename & qry_base != seed_microbact) |
       (qry_base == seed_microbact & ref_base %in% microbact_dedup$filename & ref_base != seed_microbact))
]
fma_neighbors[, partner_file := ifelse(ref_base == seed_microbact, qry_base, ref_base)]
setorder(fma_neighbors, -ANI, -min_af, partner_file)
microbact_ordered_files <- unique(c(
  seed_microbact,
  fma_neighbors$partner_file,
  sort(microbact_dedup$filename)
))[1:128L]

microbact_ladder <- microbact_dedup[match(microbact_ordered_files, filename)]
stopifnot(nrow(microbact_ladder) == 128L, uniqueN(microbact_ladder$genome_sha256) == 128L)

# --- Track C1/C2: Streptomyces nested 128-genome ladder ---
normalize_isolate_key <- function(fasta_filename) {
  clean_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", fasta_filename)
  if (grepl("^GC[FA]_", clean_stem)) {
    return(sub("^(GC[FA]_[0-9]+\\.[0-9]+).*$", "\\1", clean_stem))
  }
  prefix_token <- sub("_.*$", "", clean_stem)
  sub("^((?:P|UV)[0-9]+)[a-z]$", "\\1", prefix_token)
}

streptomyces_fasta <- genome_catalog[grepl("\\.fasta$", filename)]
streptomyces_fa_hits <- skani_edges[
  ANI >= 80.0 & min_af >= 5.0 &
    ((ref_base %in% streptomyces_fasta$filename & !(qry_base %in% streptomyces_fasta$filename)) |
       (qry_base %in% streptomyces_fasta$filename & !(ref_base %in% streptomyces_fasta$filename)))
]
streptomyces_fa_files <- sort(unique(c(
  streptomyces_fa_hits[ref_base %in% streptomyces_fasta$filename, qry_base],
  streptomyces_fa_hits[qry_base %in% streptomyces_fasta$filename, ref_base]
)))

streptomyces_candidates <- genome_catalog[filename %in% c(streptomyces_fasta$filename, streptomyces_fa_files)]
streptomyces_candidates[, is_fasta := grepl("\\.fasta$", filename)]
streptomyces_candidates[, isolate_key := vapply(filename, normalize_isolate_key, character(1))]
setorder(streptomyces_candidates, -is_fasta, filename)
streptomyces_dedup <- streptomyces_candidates[!duplicated(isolate_key) & !duplicated(genome_sha256)]

distinct_streptomyces_count <- nrow(streptomyces_dedup)
duplicates_removed_count <- nrow(streptomyces_candidates) - distinct_streptomyces_count
cat(sprintf(
  "Streptomyces audit: %d raw clade candidates (89 .fasta + %d .fa) -> %d distinct assemblies (%d duplicate .fa re-exports removed)\n",
  nrow(streptomyces_candidates),
  length(streptomyces_fa_files),
  distinct_streptomyces_count,
  duplicates_removed_count
))

seed_streptomyces <- c("P12468.fasta", "P5369.fasta", "P12413.fasta", "P12435.fasta")
stopifnot(all(seed_streptomyces %in% streptomyces_dedup$filename))
ncbi_streptomyces <- sort(streptomyces_dedup[grepl("^GCF_", filename) & !(filename %in% seed_streptomyces), filename])
other_streptomyces <- sort(setdiff(streptomyces_dedup$filename, c(seed_streptomyces, ncbi_streptomyces)))
streptomyces_core_order <- c(seed_streptomyces, ncbi_streptomyces, other_streptomyces)

if (distinct_streptomyces_count >= 128L) {
  streptomyces_ordered_files <- streptomyces_core_order[1:128L]
  supplement_rows <- streptomyces_dedup[0]
} else {
  slots_needed <- 128L - distinct_streptomyces_count
  actino_regex <- paste(
    c(
      "Streptacidiphilus", "Streptomyces", "Kitasatospora", "Rhodococcus", "Mycobacterium",
      "Mycolicibacterium", "Nocardia", "Gordonia", "Corynebacterium", "Arthrobacter",
      "Pseudarthrobacter", "Paenarthrobacter", "Cryobacterium", "Frigoribacterium",
      "Salinibacterium", "Subtercola", "Agreia", "Curtobacterium", "Clavibacter",
      "Leifsonia", "Rathayibacter", "Cellulomonas", "Nocardioides", "Kribbella",
      "Aeromicrobacterium", "Marmoricola", "Janibacter", "Intrasporangium", "Terrabacter",
      "Actinomycetota", "Actinobacteria", "Micromonospora", "Actinoplanes", "Amycolatopsis",
      "Pseudonocardia", "Saccharopolyspora", "Frankia", "Microbacterium"
    ),
    collapse = "|"
  )
  actino_seed_files <- genome_catalog[
    grepl("^GC[FA]_", filename) & grepl(actino_regex, first_header, ignore.case = TRUE),
    filename
  ]
  actino_component <- unique(c(actino_seed_files, streptomyces_candidates$filename, microbact_pool$filename))
  prev_size <- 0L
  while (length(actino_component) > prev_size) {
    prev_size <- length(actino_component)
    linked_hits <- skani_edges[
      ANI >= 78.0 & min_af >= 10.0 &
        (ref_base %in% actino_component | qry_base %in% actino_component)
    ]
    actino_component <- unique(c(actino_component, linked_hits$ref_base, linked_hits$qry_base))
  }

  supplement_pool <- genome_catalog[
    !(filename %in% streptomyces_candidates$filename) &
      !(filename %in% microbact_pool$filename) &
      !(genome_sha256 %in% streptomyces_dedup$genome_sha256) &
      total_len >= 6000000
  ]
  supplement_pool[, isolate_key := vapply(filename, normalize_isolate_key, character(1))]
  supplement_pool <- supplement_pool[!(isolate_key %in% streptomyces_dedup$isolate_key)]
  supplement_pool[, is_actinobacteria := filename %in% actino_component]
  setorder(supplement_pool, -is_actinobacteria, -total_len, filename)
  supplement_pool <- supplement_pool[!duplicated(isolate_key) & !duplicated(genome_sha256)]
  if (nrow(supplement_pool) < slots_needed) {
    stop(sprintf("Insufficient distinct >6 Mb supplement assemblies (%d < %d)", nrow(supplement_pool), slots_needed))
  }
  supplement_rows <- supplement_pool[1:slots_needed]
  streptomyces_ordered_files <- c(streptomyces_core_order, supplement_rows$filename)
}

combined_strepto_pool <- rbind(streptomyces_dedup, supplement_rows, fill = TRUE)
streptomyces_ladder <- combined_strepto_pool[match(streptomyces_ordered_files, filename)]
stopifnot(nrow(streptomyces_ladder) == 128L, uniqueN(streptomyces_ladder$genome_sha256) == 128L)

writeLines(microbact_ladder$file_path, file.path(ladder_output_dir, "microbacterium_ladder_128.txt"))
writeLines(streptomyces_ladder$file_path, file.path(ladder_output_dir, "streptomyces_ladder_128.txt"))

ladder_sizes <- c(2L, 4L, 8L, 16L, 32L, 64L, 128L)
for (genome_size_value in ladder_sizes) {
  writeLines(
    microbact_ladder$file_path[1:genome_size_value],
    file.path(ladder_output_dir, sprintf("microbacterium_N%03d.txt", genome_size_value))
  )
  writeLines(
    streptomyces_ladder$file_path[1:genome_size_value],
    file.path(ladder_output_dir, sprintf("streptomyces_N%03d.txt", genome_size_value))
  )
}

ladder_metadata <- rbind(
  microbact_ladder[, .(
    cohort = "microbacterium",
    ladder_rank = seq_len(.N),
    file_path,
    filename,
    genome_sha256,
    total_len,
    gc_pct,
    n_contigs,
    origin_tag = "microbacterium_fna"
  )],
  streptomyces_ladder[, .(
    cohort = "streptomyces",
    ladder_rank = seq_len(.N),
    file_path,
    filename,
    genome_sha256,
    total_len,
    gc_pct,
    n_contigs,
    origin_tag = ifelse(
      seq_len(.N) <= distinct_streptomyces_count,
      "distinct_streptomyces",
      ifelse(is_actinobacteria, "supplement_actinobacteria_gt6mb", "supplement_large_gt6mb")
    )
  )]
)
fwrite(ladder_metadata, file.path(ladder_output_dir, "ladder_genome_metadata.tsv"), sep = "\t")

audit_payload <- list(
  microbacterium = list(
    raw_pool_count = nrow(microbact_pool),
    deduplicated_sha256_count = nrow(microbact_dedup),
    ladder_size = 128L,
    seed_pair = microbact_ladder$filename[1:2],
    mean_genome_mb_128 = mean(microbact_ladder$total_len) / 1e6,
    mean_gc_pct_128 = mean(microbact_ladder$gc_pct)
  ),
  streptomyces = list(
    raw_clade_candidates = nrow(streptomyces_candidates),
    raw_fasta_count = nrow(streptomyces_fasta),
    raw_fa_partner_count = length(streptomyces_fa_files),
    distinct_streptomyces_count = distinct_streptomyces_count,
    duplicate_reexports_removed = duplicates_removed_count,
    supplemented_slots_count = nrow(supplement_rows),
    actinobacteria_supplement_count = if (nrow(supplement_rows) > 0L) sum(supplement_rows$is_actinobacteria) else 0L,
    non_actinobacteria_large_supplement_count = if (nrow(supplement_rows) > 0L) sum(!supplement_rows$is_actinobacteria) else 0L,
    pure_streptomyces_through_n = max(ladder_sizes[ladder_sizes <= distinct_streptomyces_count]),
    seed_pair = streptomyces_ladder$filename[1:2],
    mean_genome_mb_distinct = mean(streptomyces_dedup$total_len) / 1e6,
    mean_gc_pct_distinct = mean(streptomyces_dedup$gc_pct),
    mean_genome_mb_128 = mean(streptomyces_ladder$total_len) / 1e6,
    mean_gc_pct_128 = mean(streptomyces_ladder$gc_pct),
    supplemented_assemblies = if (nrow(supplement_rows) > 0L) {
      supplement_rows[, .(
        ladder_rank = distinct_streptomyces_count + seq_len(.N),
        filename,
        total_len,
        gc_pct,
        is_actinobacteria
      )]
    } else {
      list()
    }
  )
)
write_json(audit_payload, file.path(ladder_output_dir, "ladder_audit.json"), auto_unbox = TRUE, pretty = TRUE)
RSCRIPT

  rm -rf "${BENCH_SCRATCH_DIR}"
fi

# Verify strict nesting invariant for every N
for ladder_size in 2 4 8 16 32 64 128; do
  padded_size="$(printf "%03d" "${ladder_size}")"
  for cohort_name in microbacterium streptomyces; do
    prefix_file="${LADDER_DIR}/${cohort_name}_N${padded_size}.txt"
    full_file="${LADDER_DIR}/${cohort_name}_ladder_128.txt"
    if ! cmp -s <(head -n "${ladder_size}" "${full_file}") "${prefix_file}"; then
      echo "ERROR: Nesting violation detected for ${cohort_name} ladder_size=${ladder_size}" >&2
      exit 1
    fi
  done
done

SCALING_HEADER="track\tn_genomes\tmean_genome_mb\ttotal_pairs\tok_pairs\tprefiltered_pairs\tpass_rate_pct\twall_clock_sec\tpeak_rss_mb\tcpu_pct\tfasta_qc_ms\tskani_ms\tmakedb_ms\talign_ms_sum\thsp_trim_ms_sum\tbootstrap_ms_sum\tsec_per_total_pair\tsec_per_ok_pair\trust_overhead_pct"
if [[ "${RESUME_MODE}" -eq 0 || ! -s "${SCALING_TSV}" ]]; then
  printf "%b\n" "${SCALING_HEADER}" > "${SCALING_TSV}"
fi

STAGING_HEADER="track\tn_genomes\tstaged_genomes\tjobs\tthreads_per_blast\tmakedb_ms\twall_clock_sec\tmakedb_speedup_vs_j1\twall_speedup_vs_j1"
if [[ "${RESUME_MODE}" -eq 0 || ! -s "${STAGING_TSV}" ]]; then
  printf "%b\n" "${STAGING_HEADER}" > "${STAGING_TSV}"
fi

checkpoint_has_scaling_row() {
  local target_track="$1"
  local target_size="$2"
  awk -F'\t' -v check_track="${target_track}" -v check_size="${target_size}" '
    NR > 1 {
      clean_col1 = $1
      gsub(/"/, "", clean_col1)
      if (clean_col1 == check_track && $2 == check_size) {
        found_row = 1
        exit
      }
    }
    END { exit(found_row ? 0 : 1) }
  ' "${SCALING_TSV}"
}

checkpoint_has_staging_row() {
  local target_size="$1"
  local target_jobs="$2"
  awk -F'\t' -v check_size="${target_size}" -v check_jobs="${target_jobs}" '
    NR > 1 && $2 == check_size && $4 == check_jobs { found_row = 1; exit }
    END { exit(found_row ? 0 : 1) }
  ' "${STAGING_TSV}"
}

run_single_scaling_point() {
  local track_name="$1"
  local genome_count="$2"
  local worker_count="$3"
  local record_mode="$4" # scaling | staging

  local padded_size
  padded_size="$(printf "%03d" "${genome_count}")"
  local cohort_name=""
  local extra_flags=()
  case "${track_name}" in
    microbacterium_prefiltered)
      cohort_name="microbacterium"
      extra_flags=(--prefilter-ani 80.0 --prefilter-af 5.0)
      ;;
    microbacterium_unprefiltered)
      cohort_name="microbacterium"
      extra_flags=()
      ;;
    streptomyces_prefiltered)
      cohort_name="streptomyces"
      extra_flags=(--prefilter-ani 85.0 --prefilter-af 5.0)
      ;;
    streptomyces_unprefiltered)
      cohort_name="streptomyces"
      extra_flags=()
      ;;
    *)
      echo "ERROR: Unknown track '${track_name}'" >&2
      exit 1
      ;;
  esac

  local input_list_path="${LADDER_DIR}/${cohort_name}_N${padded_size}.txt"
  local point_scratch="${BENCH_SCRATCH_DIR}/run_${track_name}_N${padded_size}_j${worker_count}"
  rm -rf "${point_scratch}"
  mkdir -p "${point_scratch}"

  local out_tsv_path="${point_scratch}/results.tsv"
  local manifest_json_path="${point_scratch}/manifest.json"
  local time_log_path="${point_scratch}/time_verbose.log"

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] Running ${record_mode}: track=${track_name} genome_count=${genome_count} jobs=${worker_count} threads=${THREADS_PER_BLAST} ..."
  local start_ns end_ns
  start_ns="$(date +%s%N)"
  TMPDIR="${point_scratch}" /usr/bin/time -v \
    "${DDDH_WRAPPER_BIN}" all-vs-all \
      --preset ggdc3 \
      --calibrate \
      --ani \
      --bootstrap 100 \
      "${extra_flags[@]}" \
      --inputs "${input_list_path}" \
      --jobs "${worker_count}" \
      --threads-per-blast "${THREADS_PER_BLAST}" \
      --no-cache \
      --out "${out_tsv_path}" \
      --manifest "${manifest_json_path}" \
      2>"${time_log_path}"
  end_ns="$(date +%s%N)"

  if [[ "${record_mode}" == "scaling" ]]; then
    Rscript - "${track_name}" "${genome_count}" "${manifest_json_path}" "${time_log_path}" "${start_ns}" "${end_ns}" "${SCALING_TSV}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})
cli_args <- commandArgs(trailingOnly = TRUE)
track_name <- cli_args[1]
genome_count <- as.integer(cli_args[2])
manifest_path <- cli_args[3]
time_log_path <- cli_args[4]
start_ns <- as.numeric(cli_args[5])
end_ns <- as.numeric(cli_args[6])
scaling_tsv_path <- cli_args[7]

manifest_object <- fromJSON(manifest_path)
genomes_table <- as.data.table(manifest_object$genomes)
mean_genome_mb <- mean(genomes_table$total_len) / 1e6

expected_pairs <- (genome_count * (genome_count - 1L)) %/% 2L
total_pairs <- as.integer(manifest_object$summary$pairs_evaluated)
if (total_pairs != expected_pairs) {
  stop(sprintf("Pair count mismatch for %s N=%d: got %d expected %d", track_name, genome_count, total_pairs, expected_pairs))
}
failed_count <- if (!is.null(manifest_object$summary$status_counts$FAILED)) as.integer(manifest_object$summary$status_counts$FAILED) else 0L
if (failed_count > 0L) {
  stop(sprintf("Detected %d FAILED pair(s) in %s N=%d", failed_count, track_name, genome_count))
}
ok_pairs <- if (!is.null(manifest_object$summary$status_counts$OK)) as.integer(manifest_object$summary$status_counts$OK) else 0L
prefiltered_pairs <- as.integer(manifest_object$summary$prefiltered_pairs)
pass_rate_pct <- 100.0 * ok_pairs / total_pairs

wall_clock_sec <- (end_ns - start_ns) / 1e9
time_lines <- readLines(time_log_path, warn = FALSE)
rss_matches <- grep("Maximum resident set size", time_lines, value = TRUE)
peak_rss_mb <- if (length(rss_matches) > 0L) {
  as.numeric(sub(".*:\\s*", "", rss_matches[1L])) / 1024.0
} else {
  NA_real_
}
cpu_matches <- grep("Percent of CPU this job got", time_lines, value = TRUE)
cpu_pct <- if (length(cpu_matches) > 0L) {
  as.numeric(gsub("[^0-9.]", "", sub(".*:\\s*", "", cpu_matches[1L])))
} else {
  NA_real_
}

fasta_qc_ms <- as.numeric(manifest_object$timings_ms$fasta_qc_ms)
skani_ms <- as.numeric(manifest_object$timings_ms$skani_ms)
makedb_ms <- as.numeric(manifest_object$timings_ms$makedb_ms)
align_ms_sum <- as.numeric(manifest_object$timings_ms$align_ms_sum)
hsp_trim_ms_sum <- as.numeric(manifest_object$timings_ms$hsp_trim_ms_sum)
bootstrap_ms_sum <- as.numeric(manifest_object$timings_ms$bootstrap_ms_sum)

sec_per_total_pair <- wall_clock_sec / total_pairs
sec_per_ok_pair <- if (ok_pairs > 0L) wall_clock_sec / ok_pairs else NA_real_
rust_overhead_pct <- if (align_ms_sum > 0) 100.0 * (hsp_trim_ms_sum + bootstrap_ms_sum) / align_ms_sum else 0.0

row_line <- sprintf(
  "%s\t%d\t%.4f\t%d\t%d\t%d\t%.2f\t%.4f\t%.2f\t%.1f\t%.0f\t%.0f\t%.0f\t%.0f\t%.0f\t%.0f\t%.6f\t%s\t%.4f",
  track_name,
  genome_count,
  mean_genome_mb,
  total_pairs,
  ok_pairs,
  prefiltered_pairs,
  pass_rate_pct,
  wall_clock_sec,
  peak_rss_mb,
  cpu_pct,
  fasta_qc_ms,
  skani_ms,
  makedb_ms,
  align_ms_sum,
  hsp_trim_ms_sum,
  bootstrap_ms_sum,
  sec_per_total_pair,
  if (is.finite(sec_per_ok_pair)) sprintf("%.6f", sec_per_ok_pair) else "NA",
  rust_overhead_pct
)
write(row_line, file = scaling_tsv_path, append = TRUE)
cat(sprintf(
  "  [CHECKPOINTED] %-30s genome_count=%3d | ok=%4d/%4d | wall=%8.3fs | RSS=%7.2f MB | makedb=%5.0fms | overhead=%.3f%%\n",
  track_name, genome_count, ok_pairs, total_pairs, wall_clock_sec, peak_rss_mb, makedb_ms, rust_overhead_pct
))
RSCRIPT
  else
    Rscript - "${track_name}" "${genome_count}" "${worker_count}" "${THREADS_PER_BLAST}" "${out_tsv_path}" "${manifest_json_path}" "${start_ns}" "${end_ns}" "${STAGING_TSV}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})
cli_args <- commandArgs(trailingOnly = TRUE)
track_name <- cli_args[1]
genome_count <- as.integer(cli_args[2])
worker_count <- as.integer(cli_args[3])
threads_per_blast <- as.integer(cli_args[4])
out_tsv_path <- cli_args[5]
manifest_path <- cli_args[6]
start_ns <- as.numeric(cli_args[7])
end_ns <- as.numeric(cli_args[8])
staging_tsv_path <- cli_args[9]

manifest_object <- fromJSON(manifest_path)
results_table <- fread(out_tsv_path)
ok_results_table <- results_table[status == "OK"]
staged_genomes <- uniqueN(c(ok_results_table$hash_query, ok_results_table$hash_ref))
makedb_ms <- as.numeric(manifest_object$timings_ms$makedb_ms)
wall_clock_sec <- (end_ns - start_ns) / 1e9

row_line <- sprintf(
  "%s\t%d\t%d\t%d\t%d\t%.0f\t%.4f\tNA\tNA",
  track_name,
  genome_count,
  staged_genomes,
  worker_count,
  threads_per_blast,
  makedb_ms,
  wall_clock_sec
)
write(row_line, file = staging_tsv_path, append = TRUE)
cat(sprintf(
  "  [STAGING CHECKPOINT] %-28s genome_count=%3d jobs=%2d | staged=%3d | makedb=%6.0fms | wall=%7.3fs\n",
  track_name, genome_count, worker_count, staged_genomes, makedb_ms, wall_clock_sec
))
RSCRIPT
  fi

  rm -rf "${point_scratch}"
}

IFS=',' read -r -a REQUESTED_SIZES <<< "${SIZE_CSV}"
IFS=',' read -r -a REQUESTED_TRACKS <<< "${TRACK_CSV}"

echo "=== [2/4] Running 2 -> 4 -> 8 -> 16 -> 32 -> 64 -> 128 Scaling Matrix (jobs=${WORKER_JOBS}, threads=${THREADS_PER_BLAST}) ==="
for genome_count in "${REQUESTED_SIZES[@]}"; do
  for track_name in "${REQUESTED_TRACKS[@]}"; do
    if [[ "${RESUME_MODE}" -eq 1 ]] && checkpoint_has_scaling_row "${track_name}" "${genome_count}"; then
      echo "  [RESUME SKIP] ${track_name} genome_count=${genome_count} already checkpointed in ${SCALING_TSV}"
      continue
    fi
    run_single_scaling_point "${track_name}" "${genome_count}" "${WORKER_JOBS}" "scaling"
  done
done

echo "=== [3/4] Running Parallel Staging Speedup Check (64 and 128 Microbacterium prefiltered, jobs=1 vs jobs=${WORKER_JOBS}) ==="
for staging_size in 64 128; do
  if [[ "${RESUME_MODE}" -eq 1 ]] && checkpoint_has_staging_row "${staging_size}" 1; then
    echo "  [RESUME SKIP] staging microbacterium_prefiltered genome_count=${staging_size} jobs=1 already checkpointed"
  else
    run_single_scaling_point "microbacterium_prefiltered" "${staging_size}" 1 "staging"
  fi

  if [[ "${RESUME_MODE}" -eq 1 ]] && checkpoint_has_staging_row "${staging_size}" "${WORKER_JOBS}"; then
    echo "  [RESUME SKIP] staging microbacterium_prefiltered genome_count=${staging_size} jobs=${WORKER_JOBS} already checkpointed"
  else
    if checkpoint_has_scaling_row "microbacterium_prefiltered" "${staging_size}"; then
      Rscript - "${staging_size}" "${WORKER_JOBS}" "${THREADS_PER_BLAST}" "${LADDER_DIR}" "${SCALING_TSV}" "${STAGING_TSV}" <<'RSCRIPT'
suppressPackageStartupMessages(library(data.table))
cli_args <- commandArgs(trailingOnly = TRUE)
staging_size <- as.integer(cli_args[1])
worker_jobs <- as.integer(cli_args[2])
threads_per_blast <- as.integer(cli_args[3])
ladder_dir <- cli_args[4]
scaling_tsv_path <- cli_args[5]
staging_tsv_path <- cli_args[6]

scaling_table <- fread(scaling_tsv_path)
matched_row <- scaling_table[track == "microbacterium_prefiltered" & n_genomes == staging_size][1L]
staging_table <- fread(staging_tsv_path)
single_job_row <- staging_table[n_genomes == staging_size & jobs == 1L][1L]
staged_count <- if (nrow(single_job_row) == 1L) single_job_row$staged_genomes[1L] else staging_size

row_line <- sprintf(
  "microbacterium_prefiltered\t%d\t%d\t%d\t%d\t%.0f\t%.4f\tNA\tNA",
  staging_size,
  staged_count,
  worker_jobs,
  threads_per_blast,
  matched_row$makedb_ms[1L],
  matched_row$wall_clock_sec[1L]
)
write(row_line, file = staging_tsv_path, append = TRUE)
RSCRIPT
    else
      run_single_scaling_point "microbacterium_prefiltered" "${staging_size}" "${WORKER_JOBS}" "staging"
    fi
  fi
done

echo "=== [4/4] Computing power-law exponents (N >= 16), prefilter speedups, and summary JSON ==="
Rscript - "${SCALING_TSV}" "${STAGING_TSV}" "${LADDER_AUDIT_JSON}" "${SUMMARY_JSON}" "${WORKER_JOBS}" "${THREADS_PER_BLAST}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

cli_args <- commandArgs(trailingOnly = TRUE)
scaling_tsv_path <- cli_args[1]
staging_tsv_path <- cli_args[2]
ladder_audit_path <- cli_args[3]
summary_json_path <- cli_args[4]
worker_jobs <- as.integer(cli_args[5])
threads_per_blast <- as.integer(cli_args[6])

track_levels <- c(
  "microbacterium_prefiltered",
  "microbacterium_unprefiltered",
  "streptomyces_prefiltered",
  "streptomyces_unprefiltered"
)

scaling_table <- fread(scaling_tsv_path)
scaling_table[, track_order := match(track, track_levels)]
setorder(scaling_table, track_order, n_genomes)
scaling_table <- scaling_table[!duplicated(paste(track, n_genomes))]
scaling_table[, track_order := NULL]
fwrite(scaling_table, scaling_tsv_path, sep = "\t", na = "NA", quote = FALSE)

staging_table <- fread(staging_tsv_path, na.strings = "NA")
staging_table[, makedb_speedup_vs_j1 := as.numeric(makedb_speedup_vs_j1)]
staging_table[, wall_speedup_vs_j1 := as.numeric(wall_speedup_vs_j1)]
for (genome_size_value in unique(staging_table$n_genomes)) {
  single_job_mask <- staging_table$n_genomes == genome_size_value & staging_table$jobs == 1L
  if (any(single_job_mask)) {
    single_job_makedb_ms <- staging_table$makedb_ms[single_job_mask][1L]
    single_job_wall_sec <- staging_table$wall_clock_sec[single_job_mask][1L]
    size_mask <- staging_table$n_genomes == genome_size_value
    staging_table[size_mask, makedb_speedup_vs_j1 := round(single_job_makedb_ms / makedb_ms, 3)]
    staging_table[size_mask, wall_speedup_vs_j1 := round(single_job_wall_sec / wall_clock_sec, 3)]
  }
}
setorder(staging_table, n_genomes, jobs)
fwrite(staging_table, staging_tsv_path, sep = "\t", na = "NA", quote = FALSE)

power_law_list <- list()
for (track_name in unique(scaling_table$track)) {
  subset_table <- scaling_table[track == track_name & n_genomes >= 16L & wall_clock_sec > 0]
  if (nrow(subset_table) >= 2L) {
    power_fit <- lm(log(wall_clock_sec) ~ log(n_genomes), data = subset_table)
    coef_table <- summary(power_fit)$coefficients
    alpha_est <- unname(coef_table["log(n_genomes)", "Estimate"])
    alpha_se <- unname(coef_table["log(n_genomes)", "Std. Error"])
    alpha_ci <- unname(confint(power_fit)["log(n_genomes)", ])
    power_law_list[[track_name]] <- list(
      fit_n_min = min(subset_table$n_genomes),
      fit_n_max = max(subset_table$n_genomes),
      n_points = nrow(subset_table),
      alpha = alpha_est,
      alpha_se = alpha_se,
      alpha_ci95_low = alpha_ci[1L],
      alpha_ci95_high = alpha_ci[2L],
      r_squared = summary(power_fit)$r.squared
    )
  }
}

compute_prefilter_speedup <- function(cohort_prefix, target_size) {
  prefiltered_row <- scaling_table[track == paste0(cohort_prefix, "_prefiltered") & n_genomes == target_size]
  unprefiltered_row <- scaling_table[track == paste0(cohort_prefix, "_unprefiltered") & n_genomes == target_size]
  if (nrow(prefiltered_row) == 1L && nrow(unprefiltered_row) == 1L) {
    return(list(
      n_genomes = target_size,
      prefiltered_wall_sec = prefiltered_row$wall_clock_sec[1L],
      unprefiltered_wall_sec = unprefiltered_row$wall_clock_sec[1L],
      speedup_x = unprefiltered_row$wall_clock_sec[1L] / prefiltered_row$wall_clock_sec[1L],
      ok_pairs_prefiltered = prefiltered_row$ok_pairs[1L],
      total_pairs = prefiltered_row$total_pairs[1L],
      pass_rate_pct = prefiltered_row$pass_rate_pct[1L]
    ))
  }
  NULL
}

ladder_audit <- fromJSON(ladder_audit_path)
summary_payload <- list(
  compute_config = list(
    jobs = worker_jobs,
    threads_per_blast = threads_per_blast,
    total_threads = worker_jobs * threads_per_blast,
    preset = "ggdc3",
    bootstrap_replicates = 100L,
    no_cache = TRUE
  ),
  rust_overhead_pct_definition = "100 * (hsp_trim_ms_sum + bootstrap_ms_sum) / align_ms_sum",
  power_law_fits_n_ge_16 = power_law_list,
  prefilter_speedups = list(
    microbacterium_n64 = compute_prefilter_speedup("microbacterium", 64L),
    microbacterium_n128 = compute_prefilter_speedup("microbacterium", 128L),
    streptomyces_n64 = compute_prefilter_speedup("streptomyces", 64L),
    streptomyces_n128 = compute_prefilter_speedup("streptomyces", 128L)
  ),
  parallel_staging_speedup = staging_table,
  ladder_composition = ladder_audit,
  scaling_rows = scaling_table
)
write_json(summary_payload, summary_json_path, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("[benchmark_genome_scaling] Wrote %d rows -> %s\n", nrow(scaling_table), scaling_tsv_path))
cat(sprintf("[benchmark_genome_scaling] Wrote staging checks -> %s\n", staging_tsv_path))
cat(sprintf("[benchmark_genome_scaling] Wrote summary -> %s\n", summary_json_path))
RSCRIPT
