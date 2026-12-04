#!/usr/bin/env bash
set -euo pipefail

# benchmark_scaling.sh — Mb-scale (4.5 Mb) intra-pair threading, peak RSS,
# Rust btop_exact parser overhead, and multi-pair concurrency benchmark.
# Accepts optional --genome-dir <dir> (defaults to generating 4 x 4.5 Mb synthetic FASTAs in /tmp).

GENOME_DIR=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --genome-dir)
      GENOME_DIR="$2"
      shift 2
      ;;
    *)
      echo "Unknown option: $1 (supported: --genome-dir <dir>)" >&2
      exit 1
      ;;
  esac
done

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUTPUT_DIR="${REPO_ROOT}/04_results/benchmarks"
mkdir -p "${OUTPUT_DIR}"
BENCHMARK_TSV_OUT="${OUTPUT_DIR}/threading_benchmark.tsv"

DDDH_BIN="$(command -v dddh-core 2>/dev/null || echo "${REPO_ROOT}/02_scripts/core_rust/target/release/dddh-core")"
if [[ ! -x "${DDDH_BIN}" ]]; then
  echo "ERROR: dddh-core binary not found on PATH or at ${DDDH_BIN}" >&2
  exit 1
fi
BLASTN_CMD="$(command -v blastn || echo "${BLASTN_BIN:-}")"
MAKEDB_CMD="$(command -v makeblastdb || echo "${MAKEBLASTDB_BIN:-}")"
if [[ -z "${BLASTN_CMD}" || -z "${MAKEDB_CMD}" ]]; then
  echo "ERROR: blastn / makeblastdb not found on PATH (run inside 'mamba run -n dddh')" >&2
  exit 1
fi

TEMP_WORKDIR="$(mktemp -d "${TMPDIR:-/tmp}/dddh_bench.XXXXXX")"
trap 'rm -rf "${TEMP_WORKDIR}"' EXIT

if [[ -z "${GENOME_DIR}" ]]; then
  GENOME_DIR="${TEMP_WORKDIR}/genomes_4p5Mb"
  mkdir -p "${GENOME_DIR}"
  echo "[1/4] Generating 4 deterministic 4.5 Mb bacterial-scale synthetic genomes in ${GENOME_DIR}..."
  Rscript - "${GENOME_DIR}" <<'RSCRIPT'
output_dir <- commandArgs(trailingOnly = TRUE)[1]
set.seed(20261204L)
nucleotide_alphabet <- c("A", "C", "G", "T")

write_contig_fasta <- function(output_path, sequence_vector, contig_sizes, contig_prefix) {
  file_connection <- file(output_path, open = "wt")
  on.exit(close(file_connection), add = TRUE)
  base_offset <- 1L
  for (contig_index in seq_along(contig_sizes)) {
    current_size <- contig_sizes[contig_index]
    contig_slice <- sequence_vector[base_offset:(base_offset + current_size - 1L)]
    base_offset <- base_offset + current_size
    writeLines(sprintf(">%s_ctg%02d", contig_prefix, contig_index), file_connection)
    sequence_string <- paste(contig_slice, collapse = "")
    line_starts <- seq(1L, nchar(sequence_string), by = 800L)
    line_ends <- pmin(line_starts + 799L, nchar(sequence_string))
    writeLines(substring(sequence_string, line_starts, line_ends), file_connection)
  }
}

mutate_iid_vectorized <- function(sequence_vector, mutation_count) {
  mutated_sequence <- sequence_vector
  mutation_positions <- sample.int(length(mutated_sequence), size = mutation_count, replace = FALSE)
  current_indices <- match(mutated_sequence[mutation_positions], nucleotide_alphabet)
  random_shifts <- sample.int(3L, size = mutation_count, replace = TRUE)
  mutated_sequence[mutation_positions] <- nucleotide_alphabet[((current_indices - 1L + random_shifts) %% 4L) + 1L]
  mutated_sequence
}

contig_sizes <- c(
  800000L, 600000L, 500000L, 450000L, 400000L, 350000L, 300000L, 250000L,
  200000L, 180000L, 150000L, 120000L, 100000L, 60000L, 40000L
)

genome_one <- sample(nucleotide_alphabet, 4500000L, replace = TRUE, prob = c(0.225, 0.275, 0.275, 0.225))
repeat_5kb <- sample(nucleotide_alphabet, 5000L, replace = TRUE, prob = c(0.225, 0.275, 0.275, 0.225))
repeat_1kb <- sample(nucleotide_alphabet, 1200L, replace = TRUE, prob = c(0.225, 0.275, 0.275, 0.225))
genome_one[100001:105000] <- repeat_5kb
genome_one[900001:905000] <- repeat_5kb
genome_one[200001:201200] <- repeat_1kb
genome_one[1500001:1501200] <- repeat_1kb
genome_one[2500001:2501200] <- repeat_1kb

write_contig_fasta(file.path(output_dir, "synthetic_4p5Mb_genome1.fna"), genome_one, contig_sizes, "genome1")

genome_two_core <- mutate_iid_vectorized(genome_one, as.integer(4500000 * 0.045))
genome_two <- c(genome_two_core, mutate_iid_vectorized(repeat_5kb, 225L))
write_contig_fasta(
  file.path(output_dir, "synthetic_4p5Mb_genome2.fna"),
  genome_two,
  c(contig_sizes[-length(contig_sizes)], 45000L),
  "genome2"
)

genome_three <- c(
  mutate_iid_vectorized(genome_one[1:4250000L], as.integer(4250000 * 0.12)),
  sample(nucleotide_alphabet, 250000L, replace = TRUE, prob = c(0.20, 0.30, 0.30, 0.20))
)
write_contig_fasta(file.path(output_dir, "synthetic_4p5Mb_genome3.fna"), genome_three, contig_sizes, "genome3")

genome_four <- c(
  mutate_iid_vectorized(genome_one[1:4000000L], as.integer(4000000 * 0.18)),
  sample(nucleotide_alphabet, 500000L, replace = TRUE, prob = c(0.20, 0.30, 0.30, 0.20))
)
write_contig_fasta(file.path(output_dir, "synthetic_4p5Mb_genome4.fna"), genome_four, contig_sizes, "genome4")
cat("[generate_4p5Mb] Created 4 x 4.5 Mb synthetic genomes.\n")
RSCRIPT
fi

mapfile -t FASTA_FILES < <(find "${GENOME_DIR}" -maxdepth 1 -type f \( -name "*.fna" -o -name "*.fa" -o -name "*.fasta" -o -name "*.fna.gz" \) | sort)
if [[ "${#FASTA_FILES[@]}" -lt 2 ]]; then
  echo "ERROR: Need at least 2 FASTA files in ${GENOME_DIR}" >&2
  exit 1
fi
FIRST_FASTA="${FASTA_FILES[0]}"
SECOND_FASTA="${FASTA_FILES[1]}"

printf "scenario\tn_pairs\tjobs\tthreads_per_blast\ttotal_threads\twall_sec\tsec_per_pair\tpeak_rss_mb\tmakedb_ms\tblastn_stream_ms_sum\trust_hsp_trim_ms_sum\tstandalone_parse_trim_ms\ttrim_overhead_pct\n" > "${BENCHMARK_TSV_OUT}"

run_timed_benchmark() {
  local scenario_name="$1"
  local pair_count="$2"
  local worker_jobs="$3"
  local thread_count="$4"
  local manifest_json="$5"
  local standalone_parse_ms="$6"
  shift 6

  local time_log_path="${TEMP_WORKDIR}/time_${scenario_name}.log"
  local start_ns end_ns
  start_ns="$(date +%s%N)"
  if command -v /usr/bin/time >/dev/null 2>&1; then
    /usr/bin/time -v "$@" 2>"${time_log_path}"
  else
    "$@"
  fi
  end_ns="$(date +%s%N)"

  Rscript - "${scenario_name}" "${pair_count}" "${worker_jobs}" "${thread_count}" "${manifest_json}" "${time_log_path}" "${start_ns}" "${end_ns}" "${standalone_parse_ms}" "${BENCHMARK_TSV_OUT}" <<'RSCRIPT'
library(jsonlite)
cli_args <- commandArgs(trailingOnly = TRUE)
scenario_name <- cli_args[1]
pair_count    <- as.integer(cli_args[2])
worker_jobs   <- as.integer(cli_args[3])
thread_count  <- as.integer(cli_args[4])
manifest_json <- cli_args[5]
time_log_path <- cli_args[6]
start_ns      <- as.numeric(cli_args[7])
end_ns        <- as.numeric(cli_args[8])
standalone_ms <- cli_args[9]
tsv_out_path  <- cli_args[10]

wall_seconds <- (end_ns - start_ns) / 1e9
seconds_per_pair <- wall_seconds / pair_count
peak_rss_mb <- NA_real_
if (file.exists(time_log_path)) {
  time_lines <- readLines(time_log_path, warn = FALSE)
  rss_matches <- grep("Maximum resident set size", time_lines, value = TRUE)
  if (length(rss_matches) > 0L) {
    rss_kilobytes <- as.numeric(sub(".*:\\s*", "", rss_matches[1L]))
    if (is.finite(rss_kilobytes)) peak_rss_mb <- rss_kilobytes / 1024.0
  }
}

manifest_obj <- fromJSON(manifest_json)
makedb_ms <- manifest_obj$timings_ms$makedb_ms
blastn_ms <- manifest_obj$timings_ms$blastn_stream_ms_sum
trim_ms <- manifest_obj$timings_ms$hsp_trim_ms_sum
standalone_val <- suppressWarnings(as.numeric(standalone_ms))
trim_overhead_pct <- if (is.finite(blastn_ms) && blastn_ms > 0) 100.0 * trim_ms / blastn_ms else NA_real_

summary_line <- sprintf(
  "%s\t%d\t%d\t%d\t%d\t%.3f\t%.3f\t%s\t%d\t%d\t%d\t%s\t%s",
  scenario_name, pair_count, worker_jobs, thread_count, worker_jobs * thread_count,
  wall_seconds, seconds_per_pair,
  if (is.finite(peak_rss_mb)) sprintf("%.2f", peak_rss_mb) else "NA",
  makedb_ms, blastn_ms, trim_ms,
  if (is.finite(standalone_val)) sprintf("%.2f", standalone_val) else "NA",
  if (is.finite(trim_overhead_pct)) sprintf("%.3f", trim_overhead_pct) else "NA"
)
write(summary_line, file = tsv_out_path, append = TRUE)
cat(sprintf(
  "  %-26s | wall=%6.2fs (%5.2fs/pair) | RSS=%7s MB | makedb=%4dms blast=%6dms trim=%4dms (%s%%)\n",
  scenario_name, wall_seconds, seconds_per_pair,
  if (is.finite(peak_rss_mb)) sprintf("%.1f", peak_rss_mb) else "NA",
  makedb_ms, blastn_ms, trim_ms,
  if (is.finite(trim_overhead_pct)) sprintf("%.2f", trim_overhead_pct) else "NA"
))
RSCRIPT
}

echo "[2/4] Benchmarking standalone raw blastn -> parse-hsps btop_exact speed on 1 x 4.5 Mb pair..."
mkdir -p "${TEMP_WORKDIR}/raw_pair"
"${MAKEDB_CMD}" -in "${FIRST_FASTA}" -dbtype nucl -out "${TEMP_WORKDIR}/raw_pair/db_first" >/dev/null
"${MAKEDB_CMD}" -in "${SECOND_FASTA}" -dbtype nucl -out "${TEMP_WORKDIR}/raw_pair/db_second" >/dev/null
"${BLASTN_CMD}" -query "${FIRST_FASTA}" -db "${TEMP_WORKDIR}/raw_pair/db_second" \
  -task blastn -evalue 10 -dust no -soft_masking false -max_target_seqs 100000 -num_threads 1 \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident btop" \
  > "${TEMP_WORKDIR}/raw_pair/forward_hsps.tsv"
"${BLASTN_CMD}" -query "${SECOND_FASTA}" -db "${TEMP_WORKDIR}/raw_pair/db_first" \
  -task blastn -evalue 10 -dust no -soft_masking false -max_target_seqs 100000 -num_threads 1 \
  -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore nident btop" \
  > "${TEMP_WORKDIR}/raw_pair/reverse_hsps.tsv"

FIRST_LENGTH="$(grep -v '^>' "${FIRST_FASTA}" | tr -d '\n\r ' | wc -c)"
SECOND_LENGTH="$(grep -v '^>' "${SECOND_FASTA}" | tr -d '\n\r ' | wc -c)"
PARSE_START_NS="$(date +%s%N)"
"${DDDH_BIN}" parse-hsps \
  --hsp-tsv-ab "${TEMP_WORKDIR}/raw_pair/forward_hsps.tsv" \
  --hsp-tsv-ba "${TEMP_WORKDIR}/raw_pair/reverse_hsps.tsv" \
  --len-a "${FIRST_LENGTH}" --len-b "${SECOND_LENGTH}" \
  > "${TEMP_WORKDIR}/raw_pair/parsed_distances.tsv"
PARSE_END_NS="$(date +%s%N)"
STANDALONE_PARSE_MS="$(awk "BEGIN {printf \"%.2f\", (${PARSE_END_NS} - ${PARSE_START_NS}) / 1e6}")"
RAW_HSP_LINES="$(( $(wc -l < "${TEMP_WORKDIR}/raw_pair/forward_hsps.tsv") + $(wc -l < "${TEMP_WORKDIR}/raw_pair/reverse_hsps.tsv") ))"
echo "      Standalone Rust parse-hsps on ${RAW_HSP_LINES} raw HSP lines: ${STANDALONE_PARSE_MS} ms"

echo "[3/4] Part A: Single 4.5 Mb pair intra-pair thread scaling (1 vs 2 vs 4 BLAST threads, --no-cache)..."
for thread_count in 1 2 4; do
  run_timed_benchmark "single_pair_t${thread_count}" 1 1 "${thread_count}" \
    "${TEMP_WORKDIR}/manifest_single_${thread_count}.json" "${STANDALONE_PARSE_MS}" \
    "${DDDH_BIN}" pair --fasta-a "${FIRST_FASTA}" --fasta-b "${SECOND_FASTA}" --no-cache \
    --threads-per-blast "${thread_count}" \
    --out "${TEMP_WORKDIR}/output_single_${thread_count}.tsv" \
    --manifest "${TEMP_WORKDIR}/manifest_single_${thread_count}.json"
done

if [[ "${#FASTA_FILES[@]}" -ge 4 ]]; then
  echo "[4/4] Part B: 4-genome all-vs-all (6 off-diagonal 4.5 Mb pairs) batch concurrency within 20-core cap..."
  for combo_spec in "6:1" "6:2" "5:4"; do
    worker_jobs="${combo_spec%%:*}"
    thread_count="${combo_spec##*:}"
    run_timed_benchmark "all6_j${worker_jobs}_t${thread_count}" 6 "${worker_jobs}" "${thread_count}" \
      "${TEMP_WORKDIR}/manifest_j${worker_jobs}_t${thread_count}.json" "NA" \
      "${DDDH_BIN}" all-vs-all --inputs "${GENOME_DIR}" --no-cache \
      --jobs "${worker_jobs}" --threads-per-blast "${thread_count}" \
      --out "${TEMP_WORKDIR}/output_j${worker_jobs}_t${thread_count}.tsv" \
      --manifest "${TEMP_WORKDIR}/manifest_j${worker_jobs}_t${thread_count}.json"
  done
fi

echo "=== Benchmark table written to ${BENCHMARK_TSV_OUT} ==="
cat "${BENCHMARK_TSV_OUT}"
