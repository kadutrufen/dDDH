#!/usr/bin/env Rscript
# cache_store.R — Sync dddh-core TSV & run_manifest.json outputs into SQLite (pair_cache.sqlite)
# and optionally export long-format Apache Parquet via arrow.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(DBI)
  library(RSQLite)
  library(jsonlite)
  library(arrow)
})

option_list <- list(
  make_option("--tsv", type = "character", default = NULL,
              help = "Comma-separated list of dddh-core TSV output paths"),
  make_option("--manifest", type = "character", default = NULL,
              help = "Optional comma-separated list of run_manifest.json paths"),
  make_option("--sqlite", type = "character", default = "04_results/pair_cache.sqlite",
              help = "Target SQLite cache database path [default: %default]"),
  make_option("--parquet-out", type = "character", default = NULL,
              help = "Optional Apache Parquet long-format output path")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (is.null(cli_options$tsv)) {
  stop("--tsv is required (one or more comma-separated TSV file paths).")
}

tsv_file_paths <- trimws(unlist(strsplit(cli_options$tsv, ",")))
tsv_file_paths <- tsv_file_paths[nzchar(tsv_file_paths)]
if (length(tsv_file_paths) == 0L || any(!file.exists(tsv_file_paths))) {
  stop("One or more --tsv paths do not exist.")
}

pair_table <- rbindlist(lapply(tsv_file_paths, fread), use.names = TRUE, fill = TRUE)
if (nrow(pair_table) == 0L) {
  stop("Input TSV files contain 0 rows.")
}

dir.create(dirname(cli_options$sqlite), recursive = TRUE, showWarnings = FALSE)
sqlite_connection <- dbConnect(RSQLite::SQLite(), cli_options$sqlite)
on.exit(dbDisconnect(sqlite_connection), add = TRUE)

dbExecute(sqlite_connection, "PRAGMA journal_mode = WAL;")
dbExecute(sqlite_connection, "PRAGMA busy_timeout = 10000;")

dbExecute(sqlite_connection, "
CREATE TABLE IF NOT EXISTS genomes (
  genome_sha256 TEXT PRIMARY KEY,
  label TEXT NOT NULL,
  input_path TEXT,
  file_sha256 TEXT,
  n_contigs INTEGER,
  total_len INTEGER,
  acgt_len INTEGER,
  ambig_len INTEGER,
  gc_pct REAL,
  contig_n50 INTEGER,
  longest_contig INTEGER,
  updated_utc TEXT NOT NULL
);")

dbExecute(sqlite_connection, "
CREATE TABLE IF NOT EXISTS pair_distances (
  pair_id TEXT NOT NULL,
  param_hash TEXT NOT NULL,
  query_label TEXT NOT NULL,
  ref_label TEXT NOT NULL,
  hash_query TEXT NOT NULL,
  hash_ref TEXT NOT NULL,
  len_query INTEGER,
  len_ref INTEGER,
  contigs_query INTEGER,
  contigs_ref INTEGER,
  gc_query REAL,
  gc_ref REAL,
  delta_gc REAL,
  d0 REAL,
  d4 REAL,
  d6 REAL,
  hsp_count_raw INTEGER,
  hsp_count_trimmed INTEGER,
  hsp_len_sum REAL,
  ident_sum REAL,
  cov_query REAL,
  cov_ref REAL,
  mean_cov REAL,
  hsp_ident_pct REAL,
  engine TEXT,
  trim_mode TEXT,
  status TEXT,
  cache_hit INTEGER,
  elapsed_ms INTEGER,
  skani_ani REAL,
  skani_af_query REAL,
  skani_af_ref REAL,
  updated_utc TEXT NOT NULL,
  PRIMARY KEY (pair_id, param_hash)
);")

existing_columns <- dbGetQuery(sqlite_connection, "PRAGMA table_info(pair_distances);")$name
extra_schema_columns <- list(
  status = "TEXT",
  skani_ani = "REAL",
  skani_af_query = "REAL",
  skani_af_ref = "REAL"
)
for (column_name in names(extra_schema_columns)) {
  if (!column_name %in% existing_columns) {
    dbExecute(
      sqlite_connection,
      sprintf("ALTER TABLE pair_distances ADD COLUMN %s %s;", column_name, extra_schema_columns[[column_name]])
    )
  }
}

dbExecute(sqlite_connection, "
CREATE TABLE IF NOT EXISTS runs (
  run_id TEXT PRIMARY KEY,
  mode TEXT,
  tool_version TEXT,
  blastn_version TEXT,
  param_hash TEXT,
  workers INTEGER,
  threads_per_blast INTEGER,
  pairs_evaluated INTEGER,
  cache_hits INTEGER,
  total_elapsed_ms INTEGER,
  manifest_json TEXT,
  recorded_utc TEXT NOT NULL
);")

timestamp_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

dbBegin(sqlite_connection)
tryCatch({
  if (!"status" %in% names(pair_table)) pair_table[, status := "OK"]
  if (!"skani_ani" %in% names(pair_table)) pair_table[, skani_ani := NA_real_]
  if (!"skani_af_query" %in% names(pair_table)) pair_table[, skani_af_query := NA_real_]
  if (!"skani_af_ref" %in% names(pair_table)) pair_table[, skani_af_ref := NA_real_]

  valid_pair_table <- pair_table[is.na(status) | status == "OK"]
  deduplicated_pairs <- unique(valid_pair_table, by = c("pair_id", "param_hash"))
  if (nrow(deduplicated_pairs) > 0L) {
    pair_statement <- dbSendStatement(sqlite_connection, "
      INSERT INTO pair_distances (
        pair_id, param_hash, query_label, ref_label, hash_query, hash_ref,
        len_query, len_ref, contigs_query, contigs_ref, gc_query, gc_ref, delta_gc,
        d0, d4, d6, hsp_count_raw, hsp_count_trimmed, hsp_len_sum, ident_sum,
        cov_query, cov_ref, mean_cov, hsp_ident_pct, engine, trim_mode, status,
        cache_hit, elapsed_ms, skani_ani, skani_af_query, skani_af_ref, updated_utc
      ) VALUES (
        ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?
      )
      ON CONFLICT(pair_id, param_hash) DO UPDATE SET
        query_label = excluded.query_label,
        ref_label = excluded.ref_label,
        d0 = excluded.d0,
        d4 = excluded.d4,
        d6 = excluded.d6,
        hsp_len_sum = excluded.hsp_len_sum,
        ident_sum = excluded.ident_sum,
        status = excluded.status,
        skani_ani = COALESCE(excluded.skani_ani, pair_distances.skani_ani),
        skani_af_query = COALESCE(excluded.skani_af_query, pair_distances.skani_af_query),
        skani_af_ref = COALESCE(excluded.skani_af_ref, pair_distances.skani_af_ref),
        updated_utc = excluded.updated_utc;
    ")
    tryCatch({
      dbBind(pair_statement, list(
        as.character(deduplicated_pairs$pair_id),
        as.character(deduplicated_pairs$param_hash),
        as.character(deduplicated_pairs$query_label),
        as.character(deduplicated_pairs$ref_label),
        as.character(deduplicated_pairs$hash_query),
        as.character(deduplicated_pairs$hash_ref),
        as.integer(deduplicated_pairs$len_query),
        as.integer(deduplicated_pairs$len_ref),
        as.integer(deduplicated_pairs$contigs_query),
        as.integer(deduplicated_pairs$contigs_ref),
        as.numeric(deduplicated_pairs$gc_query),
        as.numeric(deduplicated_pairs$gc_ref),
        as.numeric(deduplicated_pairs$delta_gc),
        as.numeric(deduplicated_pairs$d0),
        as.numeric(deduplicated_pairs$d4),
        as.numeric(deduplicated_pairs$d6),
        as.integer(deduplicated_pairs$hsp_count_raw),
        as.integer(deduplicated_pairs$hsp_count_trimmed),
        as.numeric(deduplicated_pairs$hsp_len_sum),
        as.numeric(deduplicated_pairs$ident_sum),
        as.numeric(deduplicated_pairs$cov_query),
        as.numeric(deduplicated_pairs$cov_ref),
        as.numeric(deduplicated_pairs$mean_cov),
        as.numeric(deduplicated_pairs$hsp_ident_pct),
        as.character(deduplicated_pairs$engine),
        as.character(deduplicated_pairs$trim_mode),
        as.character(deduplicated_pairs$status),
        as.integer(as.logical(deduplicated_pairs$cache_hit)),
        as.integer(deduplicated_pairs$elapsed_ms),
        as.numeric(deduplicated_pairs$skani_ani),
        as.numeric(deduplicated_pairs$skani_af_query),
        as.numeric(deduplicated_pairs$skani_af_ref),
        rep(timestamp_utc, nrow(deduplicated_pairs))
      ))
    }, finally = dbClearResult(pair_statement))
  }

  if (!is.null(cli_options$manifest)) {
    manifest_file_paths <- trimws(unlist(strsplit(cli_options$manifest, ",")))
    manifest_file_paths <- manifest_file_paths[nzchar(manifest_file_paths)]
    for (manifest_path in manifest_file_paths) {
      if (!file.exists(manifest_path)) next
      raw_manifest_text <- paste(readLines(manifest_path, warn = FALSE), collapse = "\n")
      manifest_object <- fromJSON(raw_manifest_text, simplifyVector = TRUE)
      if (!is.null(manifest_object$genomes) &&
          is.data.frame(manifest_object$genomes) &&
          nrow(manifest_object$genomes) > 0L) {
        genome_frame <- manifest_object$genomes
        genome_statement <- dbSendStatement(sqlite_connection, "
          INSERT INTO genomes (
            genome_sha256, label, input_path, file_sha256, n_contigs, total_len,
            acgt_len, ambig_len, gc_pct, contig_n50, longest_contig, updated_utc
          ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
          ON CONFLICT(genome_sha256) DO UPDATE SET
            label = excluded.label,
            input_path = excluded.input_path,
            updated_utc = excluded.updated_utc;
        ")
        tryCatch({
          dbBind(genome_statement, list(
            as.character(genome_frame$genome_sha256),
            as.character(genome_frame$label),
            as.character(genome_frame$input_path),
            as.character(genome_frame$file_sha256),
            as.integer(genome_frame$n_contigs),
            as.integer(genome_frame$total_len),
            as.integer(genome_frame$acgt_len),
            as.integer(genome_frame$ambig_len),
            as.numeric(genome_frame$gc_pct),
            as.integer(genome_frame$contig_n50),
            as.integer(genome_frame$longest_contig),
            rep(timestamp_utc, nrow(genome_frame))
          ))
        }, finally = dbClearResult(genome_statement))
      }

      run_identifier <- sprintf(
        "%s_%s_%s",
        manifest_object$mode,
        manifest_object$parameters$param_hash,
        basename(manifest_path)
      )
      dbExecute(sqlite_connection, "
        INSERT OR REPLACE INTO runs (
          run_id, mode, tool_version, blastn_version, param_hash, workers,
          threads_per_blast, pairs_evaluated, cache_hits, total_elapsed_ms,
          manifest_json, recorded_utc
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?);
      ", params = list(
        run_identifier,
        as.character(manifest_object$mode),
        as.character(manifest_object$tool_version),
        as.character(manifest_object$blastn_version),
        as.character(manifest_object$parameters$param_hash),
        as.integer(manifest_object$parallelism$workers),
        as.integer(manifest_object$parallelism$threads_per_blast),
        as.integer(manifest_object$summary$pairs_evaluated),
        as.integer(manifest_object$summary$cache_hits),
        as.integer(manifest_object$summary$total_elapsed_ms),
        raw_manifest_text,
        timestamp_utc
      ))
    }
  }
  dbCommit(sqlite_connection)
}, error = function(database_error) {
  dbRollback(sqlite_connection)
  stop(database_error)
})

if (!is.null(cli_options$`parquet-out`)) {
  dir.create(dirname(cli_options$`parquet-out`), recursive = TRUE, showWarnings = FALSE)
  cached_rows_table <- dbReadTable(sqlite_connection, "pair_distances")
  arrow::write_parquet(cached_rows_table, cli_options$`parquet-out`)
}

total_cached_rows <- dbGetQuery(
  sqlite_connection,
  "SELECT COUNT(*) AS row_count FROM pair_distances"
)$row_count[1L]
cat(sprintf(
  "[cache_store.R] Synced %d input rows into %s (total unique cached pair-param rows: %d)\n",
  nrow(pair_table),
  cli_options$sqlite,
  total_cached_rows
))
