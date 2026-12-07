#!/usr/bin/env bash
set -euo pipefail

# stress_test_50_batches.sh — Execute 50 overlapping dddh-core batches concurrently via Nextflow
# against a single shared pair/BLASTDB cache directory, verifying zero cache corruptions,
# zero makeblastdb staging races, exact duplicate agreement, and clean SQLite/Parquet sync.

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT_DIR="${REPO_ROOT}/04_results/stress_test_50_batches"
BATCH_COUNT=50
PAIRS_PER_BATCH=4
MAX_FORKS=20
WORD_SIZE=38
BOOTSTRAP_REPS=100

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir)
      OUT_DIR="$2"
      shift 2
      ;;
    --batches)
      BATCH_COUNT="$2"
      shift 2
      ;;
    --pairs-per-batch)
      PAIRS_PER_BATCH="$2"
      shift 2
      ;;
    --max-forks)
      MAX_FORKS="$2"
      shift 2
      ;;
    --word-size)
      WORD_SIZE="$2"
      shift 2
      ;;
    --bootstrap)
      BOOTSTRAP_REPS="$2"
      shift 2
      ;;
    *)
      echo "Unknown option: $1 (supported: --out-dir <dir> --batches <N> --pairs-per-batch <N> --max-forks <N> --word-size <N> --bootstrap <N>)" >&2
      exit 1
      ;;
  esac
done

for required_cmd in dddh-core blastn makeblastdb Rscript nextflow java; do
  if ! command -v "${required_cmd}" >/dev/null 2>&1; then
    echo "ERROR: Required command '${required_cmd}' not found on PATH." >&2
    exit 1
  fi
done

MANIFESTS_DIR="${OUT_DIR}/manifests"
SHARED_CACHE_DIR="${OUT_DIR}/shared_cache"
SQLITE_PATH="${OUT_DIR}/stress_cache.sqlite"
NF_PUBLISH_DIR="${OUT_DIR}/nf_publish"
NF_WORK_DIR="${OUT_DIR}/nf_work"
NF_LAUNCH_DIR="${OUT_DIR}/nf_launch"
SYNTH_FALLBACK_DIR="${OUT_DIR}/synthetic_pool"
COMBINED_MANIFEST="${OUT_DIR}/combined_50_batches.tsv"
SUMMARY_TSV="${OUT_DIR}/stress_test_summary.tsv"
TIME_LOG="${OUT_DIR}/time_metrics.log"

rm -rf "${MANIFESTS_DIR}" "${SHARED_CACHE_DIR}" "${NF_PUBLISH_DIR}" "${NF_WORK_DIR}" "${NF_LAUNCH_DIR}" "${SYNTH_FALLBACK_DIR}"
rm -f "${SQLITE_PATH}" "${COMBINED_MANIFEST}" "${SUMMARY_TSV}" "${TIME_LOG}"
mkdir -p "${MANIFESTS_DIR}" "${SHARED_CACHE_DIR}" "${NF_PUBLISH_DIR}" "${NF_WORK_DIR}" "${NF_LAUNCH_DIR}"

echo "[stress] Selecting 12-genome pool & generating ${BATCH_COUNT} overlapping ${PAIRS_PER_BATCH}-pair manifests..."
Rscript - "${REPO_ROOT}" "${OUT_DIR}" "${MANIFESTS_DIR}" "${COMBINED_MANIFEST}" "${SYNTH_FALLBACK_DIR}" "${BATCH_COUNT}" "${PAIRS_PER_BATCH}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
})

cli_args <- commandArgs(trailingOnly = TRUE)
repo_root <- cli_args[1]
out_dir <- cli_args[2]
manifests_dir <- cli_args[3]
combined_manifest_path <- cli_args[4]
synth_fallback_dir <- cli_args[5]
batch_count <- as.integer(cli_args[6])
pairs_per_batch <- as.integer(cli_args[7])

synth_dir <- file.path(repo_root, "01_data", "synthetic")
synth_candidates <- file.path(synth_dir, c(
  "synthetic_reference_genome.fna",
  "synthetic_95pct_extra_repeats.fna",
  "synthetic_72pct_partial_gc_shift.fna"
))
if (!all(file.exists(synth_candidates))) {
  dir.create(synth_fallback_dir, recursive = TRUE, showWarnings = FALSE)
  status_code <- system2(
    "Rscript",
    c(file.path(repo_root, "02_scripts", "tests", "generate_synthetic.R"), "--out-dir", synth_fallback_dir)
  )
  if (status_code != 0L) stop("Failed generating synthetic genomes for stress pool.")
  synth_candidates <- file.path(synth_fallback_dir, c(
    "synthetic_reference_genome.fna",
    "synthetic_95pct_extra_repeats.fna",
    "synthetic_72pct_partial_gc_shift.fna"
  ))
}

selected_genomes <- synth_candidates

real_genome_dir <- file.path(repo_root, "01_data", "bacterial_genomes")
if (dir.exists(real_genome_dir)) {
  real_fastas <- sort(list.files(
    real_genome_dir,
    pattern = "\\.(fa|fna|fasta|fas)(\\.gz)?$",
    full.names = TRUE,
    ignore.case = TRUE
  ))
  if (length(real_fastas) > 0L) {
    file_sizes <- file.info(real_fastas)$size
    preferred_mask <- is.finite(file_sizes) & file_sizes >= 1.5e6 & file_sizes <= 4.5e6
    preferred_fastas <- real_fastas[preferred_mask]
    if (length(preferred_fastas) < 9L) {
      ordered_indices <- order(abs(file_sizes - 2.8e6))
      preferred_fastas <- real_fastas[ordered_indices]
    }
    chosen_real <- head(preferred_fastas, 9L)
    selected_genomes <- c(selected_genomes, chosen_real)
  }
}

# Fallback synthetic variants if fewer than 12 assemblies are present on disk
if (length(selected_genomes) < 12L) {
  dir.create(synth_fallback_dir, recursive = TRUE, showWarnings = FALSE)
  template_lines <- readLines(selected_genomes[1L], warn = FALSE)
  needed_count <- 12L - length(selected_genomes)
  set.seed(20261207L)
  for (extra_index in seq_len(needed_count)) {
    extra_fasta <- file.path(synth_fallback_dir, sprintf("stress_extra_%02d.fna", extra_index))
    mutated_lines <- template_lines
    seq_indices <- which(!startsWith(mutated_lines, ">"))
    if (length(seq_indices) > 0L) {
      chosen_line <- seq_indices[1L]
      raw_chars <- strsplit(mutated_lines[chosen_line], "", fixed = TRUE)[[1L]]
      mutate_pos <- ((extra_index * 17L) %% length(raw_chars)) + 1L
      raw_chars[mutate_pos] <- if (raw_chars[mutate_pos] == "A") "T" else "A"
      mutated_lines[chosen_line] <- paste(raw_chars, collapse = "")
    }
    writeLines(mutated_lines, extra_fasta)
    selected_genomes <- c(selected_genomes, extra_fasta)
  }
}

selected_genomes <- selected_genomes[seq_len(12L)]

# Enumerate all unordered pairs (66 unique pairs across 12 genomes) and shuffle deterministically
all_pair_rows <- list()
for (first_index in seq_len(length(selected_genomes) - 1L)) {
  for (second_index in seq(first_index + 1L, length(selected_genomes))) {
    all_pair_rows[[length(all_pair_rows) + 1L]] <- data.table(
      fasta_a = selected_genomes[first_index],
      fasta_b = selected_genomes[second_index]
    )
  }
}
unique_pair_pool <- rbindlist(all_pair_rows)
set.seed(20261207L)
# Use a subset of 55 unique pairs cycled/shuffled to yield 200 evaluations (~3.6x redundancy across 50 batches)
pool_subset <- unique_pair_pool[sample.int(nrow(unique_pair_pool), size = min(55L, nrow(unique_pair_pool)))]

total_rows_needed <- batch_count * pairs_per_batch
manifest_chunks <- vector("list", batch_count)
repeated_indices <- rep(seq_len(nrow(pool_subset)), length.out = total_rows_needed)
shuffled_indices <- sample(repeated_indices, size = total_rows_needed, replace = FALSE)

for (batch_index in seq_len(batch_count)) {
  start_pos <- (batch_index - 1L) * pairs_per_batch + 1L
  end_pos <- batch_index * pairs_per_batch
  chunk_table <- copy(pool_subset[shuffled_indices[start_pos:end_pos]])
  # Flip query/ref order on alternating batches to stress canonical pair symmetry under concurrency
  if (batch_index %% 2L == 0L) {
    chunk_table[, `:=`(fasta_a = fasta_b, fasta_b = fasta_a)]
  }
  chunk_file <- file.path(manifests_dir, sprintf("batch_%02d.tsv", batch_index))
  fwrite(chunk_table, chunk_file, sep = "\t", quote = FALSE)
  manifest_chunks[[batch_index]] <- chunk_table
}

combined_table <- rbindlist(manifest_chunks)
fwrite(combined_table, combined_manifest_path, sep = "\t", quote = FALSE)
cat(sprintf(
  "[stress] Generated %d manifests (%d total evaluations across %d unique pairs from %d genomes)\n",
  batch_count, nrow(combined_table), nrow(pool_subset), length(selected_genomes)
))
RSCRIPT

echo "[stress] Running 50 concurrent Nextflow batches against shared cache (${SHARED_CACHE_DIR})..."
DDDH_ABS_BIN="$(command -v dddh-core)"
START_EPOCH="$(date +%s.%N)"

set +e
if command -v /usr/bin/time >/dev/null 2>&1; then
  (
    cd "${NF_LAUNCH_DIR}" && \
    /usr/bin/time -v -o "${TIME_LOG}" \
      nextflow run "${REPO_ROOT}/02_scripts/workflows/dddh_pipeline.nf" \
        -c "${REPO_ROOT}/02_scripts/workflows/nextflow.config" \
        -profile local \
        -work-dir "${NF_WORK_DIR}" \
        --pairs_manifest "${COMBINED_MANIFEST}" \
        --batch_size "${PAIRS_PER_BATCH}" \
        --max_concurrent_batches "${MAX_FORKS}" \
        --threads_per_blast 1 \
        --engine blastn \
        --word_size "${WORD_SIZE}" \
        --bootstrap "${BOOTSTRAP_REPS}" \
        --dddh_bin "${DDDH_ABS_BIN}" \
        --cache_dir "${SHARED_CACHE_DIR}" \
        --sqlite_path "${SQLITE_PATH}" \
        --outdir "${NF_PUBLISH_DIR}"
  )
  NF_EXIT_CODE=$?
else
  (
    cd "${NF_LAUNCH_DIR}" && \
    nextflow run "${REPO_ROOT}/02_scripts/workflows/dddh_pipeline.nf" \
      -c "${REPO_ROOT}/02_scripts/workflows/nextflow.config" \
      -profile local \
      -work-dir "${NF_WORK_DIR}" \
      --pairs_manifest "${COMBINED_MANIFEST}" \
      --batch_size "${PAIRS_PER_BATCH}" \
      --max_concurrent_batches "${MAX_FORKS}" \
      --threads_per_blast 1 \
      --engine blastn \
      --word_size "${WORD_SIZE}" \
      --bootstrap "${BOOTSTRAP_REPS}" \
      --dddh_bin "${DDDH_ABS_BIN}" \
      --cache_dir "${SHARED_CACHE_DIR}" \
      --sqlite_path "${SQLITE_PATH}" \
      --outdir "${NF_PUBLISH_DIR}"
  )
  NF_EXIT_CODE=$?
fi
set -e

END_EPOCH="$(date +%s.%N)"
# Clean Nextflow transient work & hidden log files after launch
rm -rf "${NF_WORK_DIR}" "${NF_LAUNCH_DIR}"

if [[ "${NF_EXIT_CODE}" -ne 0 ]]; then
  echo "ERROR: Nextflow 50-batch stress run failed with exit code ${NF_EXIT_CODE}." >&2
  exit "${NF_EXIT_CODE}"
fi

echo "[stress] Verifying JSON pair cache integrity, BLASTDB .ready markers, duplicate symmetry, & SQLite sync..."
Rscript - "${OUT_DIR}" "${SHARED_CACHE_DIR}" "${SQLITE_PATH}" "${NF_PUBLISH_DIR}" "${SUMMARY_TSV}" "${TIME_LOG}" "${START_EPOCH}" "${END_EPOCH}" "${BATCH_COUNT}" "${PAIRS_PER_BATCH}" "${MAX_FORKS}" <<'RSCRIPT'
suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
  library(DBI)
  library(RSQLite)
  library(arrow)
})

cli_args <- commandArgs(trailingOnly = TRUE)
out_dir <- cli_args[1]
shared_cache_dir <- cli_args[2]
sqlite_path <- cli_args[3]
nf_publish_dir <- cli_args[4]
summary_tsv_path <- cli_args[5]
time_log_path <- cli_args[6]
start_epoch <- as.numeric(cli_args[7])
end_epoch <- as.numeric(cli_args[8])
expected_batches <- as.integer(cli_args[9])
pairs_per_batch <- as.integer(cli_args[10])
configured_max_forks <- as.integer(cli_args[11])

wall_clock_seconds <- round(end_epoch - start_epoch, 3)
peak_rss_kb <- NA_integer_
if (file.exists(time_log_path)) {
  time_lines <- readLines(time_log_path, warn = FALSE)
  rss_match <- grep("Maximum resident set size", time_lines, value = TRUE)
  if (length(rss_match) > 0L) {
    extracted_digits <- sub(".*:\\s*([0-9]+).*", "\\1", rss_match[1L])
    peak_rss_kb <- suppressWarnings(as.integer(extracted_digits))
  }
}

# 1. Verify every cached pair JSON parses cleanly and no leftover .tmp files exist
pair_json_files <- list.files(
  file.path(shared_cache_dir, "pairs"),
  pattern = "\\.json$",
  recursive = TRUE,
  full.names = TRUE
)
corrupted_json_count <- 0L
for (json_file_path in pair_json_files) {
  parsed_ok <- tryCatch({
    parsed_record <- jsonlite::fromJSON(json_file_path)
    !is.null(parsed_record$pair_id) &&
      !is.null(parsed_record$d4) &&
      isTRUE(parsed_record$bootstrap_replicates > 0L) &&
      !is.null(parsed_record$d4_boot_low)
  }, error = function(parse_error) FALSE)
  if (!isTRUE(parsed_ok)) {
    corrupted_json_count <- corrupted_json_count + 1L
  }
}

leftover_tmp_entries <- list.files(
  shared_cache_dir,
  pattern = "\\.tmp\\.",
  recursive = TRUE,
  all.files = TRUE,
  include.dirs = TRUE,
  full.names = TRUE
)
leftover_tmp_count <- length(leftover_tmp_entries)

# 2. Verify every BLASTDB dir has .ready and genome.fna (0 partial staging races)
blastdb_root <- file.path(shared_cache_dir, "blastdb")
blastdb_subdirs <- list.dirs(blastdb_root, recursive = FALSE, full.names = TRUE)
blastdb_subdirs <- blastdb_subdirs[!startsWith(basename(blastdb_subdirs), ".")]
incomplete_blastdb_count <- 0L
for (subdir_path in blastdb_subdirs) {
  has_ready <- file.exists(file.path(subdir_path, ".ready"))
  has_fasta <- file.exists(file.path(subdir_path, "genome.fna"))
  if (!has_ready || !has_fasta) {
    incomplete_blastdb_count <- incomplete_blastdb_count + 1L
  }
}

# 3. Verify combined Nextflow TSV + duplicate agreement + bootstrap bounds
all_pairs_tsv <- file.path(nf_publish_dir, "all_pairs.tsv")
all_pairs_parquet <- file.path(nf_publish_dir, "all_pairs.parquet")
all_pairs <- fread(all_pairs_tsv)

expected_total_evals <- expected_batches * pairs_per_batch
stopifnot(nrow(all_pairs) == expected_total_evals)
stopifnot(all(all_pairs$status == "OK"))
stopifnot(all(is.finite(all_pairs$d4)))
stopifnot(all(
  c("d0_boot_low", "d0_boot_high", "d4_boot_low", "d4_boot_high", "d4_boot_sd", "d6_boot_low", "d6_boot_high") %in% names(all_pairs)
))
stopifnot(all(is.finite(all_pairs$d4_boot_low)), all(is.finite(all_pairs$d4_boot_high)), all(is.finite(all_pairs$d4_boot_sd)))
stopifnot(all(all_pairs$d4_boot_low <= all_pairs$d4_boot_high))

pair_consistency <- all_pairs[, .(
  eval_count = .N,
  d0_spread = max(d0) - min(d0),
  d4_spread = max(d4) - min(d4),
  d6_spread = max(d6) - min(d6),
  boot_low_spread = max(d4_boot_low) - min(d4_boot_low),
  boot_high_spread = max(d4_boot_high) - min(d4_boot_high)
), by = pair_id]

max_dup_d4_spread <- max(pair_consistency$d4_spread)
max_dup_d0_spread <- max(pair_consistency$d0_spread)
max_dup_boot_spread <- max(c(pair_consistency$boot_low_spread, pair_consistency$boot_high_spread))

# 4. Verify SQLite + Parquet state
sqlite_conn <- dbConnect(RSQLite::SQLite(), sqlite_path)
on.exit(dbDisconnect(sqlite_conn), add = TRUE)
sqlite_runs <- dbGetQuery(sqlite_conn, "SELECT COUNT(*) AS run_count FROM runs")$run_count[1L]
sqlite_unique_pairs <- dbGetQuery(sqlite_conn, "SELECT COUNT(*) AS pair_count FROM pair_distances")$pair_count[1L]
sqlite_boot_rows <- dbGetQuery(
  sqlite_conn,
  "SELECT COUNT(*) AS boot_count FROM pair_distances WHERE d4_boot_low IS NOT NULL AND d4_boot_high IS NOT NULL AND d4_boot_sd IS NOT NULL"
)$boot_count[1L]
parquet_rows <- nrow(arrow::read_parquet(all_pairs_parquet))

unique_pairs_count <- nrow(pair_consistency)
duplicate_evals <- nrow(all_pairs) - unique_pairs_count
cache_hits_reported <- sum(as.logical(all_pairs$cache_hit))
cache_hit_rate_pct <- round(100.0 * cache_hits_reported / nrow(all_pairs), 2)

stopifnot(
  corrupted_json_count == 0L,
  leftover_tmp_count == 0L,
  incomplete_blastdb_count == 0L,
  max_dup_d4_spread == 0.0,
  max_dup_d0_spread == 0.0,
  max_dup_boot_spread == 0.0,
  sqlite_runs == expected_batches,
  sqlite_unique_pairs == unique_pairs_count,
  sqlite_boot_rows == unique_pairs_count,
  parquet_rows == unique_pairs_count
)

summary_row <- data.table(
  batches_executed = expected_batches,
  pairs_per_batch = pairs_per_batch,
  max_concurrent_forks = configured_max_forks,
  total_pair_evaluations = nrow(all_pairs),
  unique_pairs = unique_pairs_count,
  duplicate_pair_evaluations = duplicate_evals,
  cache_hits_reported = cache_hits_reported,
  cache_hit_rate_pct = cache_hit_rate_pct,
  json_cache_files_verified = length(pair_json_files),
  corrupted_json_files = corrupted_json_count,
  staged_blastdbs_verified = length(blastdb_subdirs),
  incomplete_blastdb_dirs = incomplete_blastdb_count,
  leftover_tmp_files = leftover_tmp_count,
  max_duplicate_d4_spread = max_dup_d4_spread,
  max_duplicate_d0_spread = max_dup_d0_spread,
  max_duplicate_boot_spread = max_dup_boot_spread,
  sqlite_runs_recorded = sqlite_runs,
  sqlite_unique_pairs = sqlite_unique_pairs,
  sqlite_bootstrap_rows = sqlite_boot_rows,
  parquet_rows = parquet_rows,
  wall_clock_seconds = wall_clock_seconds,
  peak_rss_kb = peak_rss_kb,
  verification_status = "PASS"
)

fwrite(summary_row, summary_tsv_path, sep = "\t")
print(summary_row)
RSCRIPT

echo "[stress] 50-batch concurrent shared-cache stress test PASSED -> ${SUMMARY_TSV}"
