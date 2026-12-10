#!/usr/bin/env Rscript
# ingest_ggdc_results.R — Parse one or more GGDC 3.0 output CSV/TSV files, normalize headers
# and bracketed confidence intervals, deduplicate canonical unordered genome pairs, and
# merge onto a benchmark manifest (and optional local dddh-core baseline TSV).

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
})

option_list <- list(
  make_option("--ggdc-csv-dir", type = "character", default = NULL,
              help = "Directory containing GGDC 3.0 CSV/TSV result files"),
  make_option("--ggdc-csvs", type = "character", default = NULL,
              help = "Comma-separated list of GGDC 3.0 CSV/TSV result file paths"),
  make_option("--manifest-in", type = "character", default = NULL,
              help = "Benchmark manifest TSV (columns: fasta_a/query_fasta, fasta_b/ref_fasta, optional stratum)"),
  make_option("--local-tsv", type = "character", default = NULL,
              help = "Optional local dddh-core baseline TSV to attach pair_id and local_baseline_* columns"),
  make_option("--out-tsv", type = "character", default = NULL,
              help = "Output filled benchmark TSV path ready for validate_benchmark.R & calibrate_dddh.R"),
  make_option("--report-json", type = "character", default = NULL,
              help = "Optional JSON ingestion coverage report path"),
  make_option("--matched-only", action = "store_true", default = FALSE,
              help = "Write only manifest pairs that have finite matched GGDC d4/f2 values"),
  make_option("--require-complete", action = "store_true", default = FALSE,
              help = "Fail with non-zero status if any manifest pair is missing GGDC Formula 2 metrics")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (is.null(cli_options$`manifest-in`) || !file.exists(cli_options$`manifest-in`)) {
  stop("--manifest-in must point to an existing benchmark manifest TSV.")
}
if (is.null(cli_options$`out-tsv`)) {
  stop("--out-tsv is required.")
}
if (is.null(cli_options$`ggdc-csv-dir`) && is.null(cli_options$`ggdc-csvs`)) {
  stop("Provide at least one of --ggdc-csv-dir or --ggdc-csvs.")
}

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

normalize_header_token <- function(header_values) {
  lowered <- tolower(trimws(as.character(header_values)))
  cleaned <- gsub("[^a-z0-9]+", "_", lowered)
  cleaned <- gsub("^_+|_+$", "", cleaned)
  cleaned
}

detect_delimiter <- function(sample_lines) {
  candidates <- c("\t", ";", ",")
  best_delimiter <- ","
  best_field_count <- 1L
  for (candidate_sep in candidates) {
    split_counts <- vapply(sample_lines, function(text_line) {
      length(strsplit(text_line, candidate_sep, fixed = TRUE)[[1L]])
    }, integer(1))
    median_count <- stats::median(split_counts)
    if (median_count > best_field_count) {
      best_field_count <- median_count
      best_delimiter <- candidate_sep
    }
  }
  best_delimiter
}

parse_numeric_column <- function(raw_values) {
  text_values <- trimws(as.character(raw_values))
  text_values[text_values %in% c("", "NA", "na", "NaN", "null", "-", "n.d.", "N/A")] <- NA_character_
  text_values <- gsub("%", "", text_values, fixed = TRUE)
  suppressWarnings(as.numeric(text_values))
}

parse_confidence_interval_bounds <- function(raw_values) {
  text_values <- trimws(as.character(raw_values))
  row_count <- length(text_values)
  ci_low <- rep(NA_real_, row_count)
  ci_high <- rep(NA_real_, row_count)

  for (item_index in seq_len(row_count)) {
    entry_text <- text_values[item_index]
    if (is.na(entry_text) || !nzchar(entry_text) || entry_text %in% c("NA", "na", "-", "n.d.")) {
      next
    }
    extracted_matches <- gregexpr("[0-9]+(?:\\.[0-9]+)?", entry_text, perl = TRUE)
    numeric_tokens <- regmatches(entry_text, extracted_matches)[[1L]]
    if (length(numeric_tokens) >= 2L) {
      first_bound <- suppressWarnings(as.numeric(numeric_tokens[1L]))
      second_bound <- suppressWarnings(as.numeric(numeric_tokens[2L]))
      if (is.finite(first_bound) && is.finite(second_bound)) {
        ci_low[item_index] <- min(first_bound, second_bound)
        ci_high[item_index] <- max(first_bound, second_bound)
      }
    }
  }
  list(low = ci_low, high = ci_high)
}

split_delimited_row <- function(raw_line, field_separator) {
  parsed_frame <- utils::read.table(
    text = raw_line,
    sep = field_separator,
    quote = "\"'",
    stringsAsFactors = FALSE,
    colClasses = "character",
    fill = TRUE,
    comment.char = "",
    check.names = FALSE
  )
  as.character(unlist(parsed_frame[1L, ], use.names = FALSE))
}

find_first_matching_column <- function(normalized_headers, exact_candidates, regex_patterns = character(0)) {
  for (candidate_name in exact_candidates) {
    match_indices <- which(normalized_headers == candidate_name)
    if (length(match_indices) > 0L) {
      return(match_indices[1L])
    }
  }
  for (pattern_text in regex_patterns) {
    match_indices <- which(grepl(pattern_text, normalized_headers, perl = TRUE))
    if (length(match_indices) > 0L) {
      return(match_indices[1L])
    }
  }
  NA_integer_
}

read_single_ggdc_file <- function(csv_file_path) {
  raw_lines <- readLines(csv_file_path, warn = FALSE, encoding = "UTF-8")
  raw_lines <- sub("\r$", "", raw_lines)
  raw_lines <- sub("^\ufeff", "", raw_lines)
  non_empty_lines <- raw_lines[nzchar(trimws(raw_lines))]
  non_comment_lines <- non_empty_lines[!grepl("^#", trimws(non_empty_lines))]
  if (length(non_comment_lines) < 2L) {
    stop(sprintf("GGDC input file '%s' has fewer than 2 non-empty lines.", csv_file_path))
  }

  header_sample <- non_comment_lines[seq_len(min(5L, length(non_comment_lines)))]
  field_separator <- detect_delimiter(header_sample)

  first_row_cells <- split_delimited_row(non_comment_lines[1L], field_separator)
  second_row_cells <- split_delimited_row(non_comment_lines[2L], field_separator)
  first_row_norm <- normalize_header_token(first_row_cells)
  second_row_norm <- normalize_header_token(second_row_cells)

  is_two_row_grouped_header <- any(grepl("formula_?1|formula_?2|formula_?3", first_row_norm)) &&
    any(second_row_norm %in% c("dddh", "ddh", "distance", "model_c_i", "c_i"))

  skip_line_count <- 1L
  if (is_two_row_grouped_header) {
    skip_line_count <- 2L
    max_columns <- max(length(first_row_norm), length(second_row_norm))
    length(first_row_norm) <- max_columns
    length(second_row_norm) <- max_columns
    active_group <- ""
    combined_headers <- character(max_columns)
    for (col_index in seq_len(max_columns)) {
      top_token <- first_row_norm[col_index]
      sub_header_token <- second_row_norm[col_index]
      if (!is.na(top_token) && nzchar(top_token)) {
        if (grepl("formula_?1|\\bd0\\b", top_token)) {
          active_group <- "f1"
        } else if (grepl("formula_?2|\\bd4\\b", top_token)) {
          active_group <- "f2"
        } else if (grepl("formula_?3|\\bd6\\b", top_token)) {
          active_group <- "f3"
        } else {
          active_group <- ""
        }
      }
      if (!is.na(sub_header_token) && nzchar(sub_header_token)) {
        is_formula_subcol <- sub_header_token %in% c(
          "ddh", "dddh", "model_c_i", "c_i", "ci", "distance", "prob_ddh_70", "prob_dddh_70"
        ) || grepl("^prob", sub_header_token)
        combined_headers[col_index] <- if (nzchar(active_group) && is_formula_subcol) {
          paste0(active_group, "_", sub_header_token)
        } else {
          sub_header_token
        }
      } else if (!is.na(top_token) && nzchar(top_token)) {
        combined_headers[col_index] <- top_token
      } else {
        combined_headers[col_index] <- paste0("col_", col_index)
      }
    }
    raw_headers <- combined_headers
  } else {
    raw_headers <- first_row_norm
  }

  data_text <- paste(non_comment_lines[(skip_line_count + 1L):length(non_comment_lines)], collapse = "\n")
  if (!nzchar(trimws(data_text))) {
    return(data.table())
  }
  parsed_table <- fread(
    text = data_text,
    sep = field_separator,
    header = FALSE,
    colClasses = "character",
    fill = TRUE,
    quote = "\"",
    data.table = TRUE
  )
  if (ncol(parsed_table) > length(raw_headers)) {
    extra_count <- ncol(parsed_table) - length(raw_headers)
    raw_headers <- c(raw_headers, paste0("extra_col_", seq_len(extra_count)))
  } else if (length(raw_headers) > ncol(parsed_table)) {
    raw_headers <- raw_headers[seq_len(ncol(parsed_table))]
  }

  # Disambiguate positional repeated headers (DDH, Model C.I., Distance) if present 3 times
  occurrence_counts <- list()
  unique_headers <- character(length(raw_headers))
  for (col_index in seq_along(raw_headers)) {
    token_name <- raw_headers[col_index]
    seen_before <- occurrence_counts[[token_name]]
    if (is.null(seen_before)) seen_before <- 0L
    occurrence_counts[[token_name]] <- seen_before + 1L
    unique_headers[col_index] <- if (seen_before == 0L) {
      token_name
    } else {
      paste0(token_name, "_dup", seen_before)
    }
  }
  setnames(parsed_table, unique_headers)

  query_column_index <- find_first_matching_column(
    unique_headers,
    c("query_genome", "query", "query_fasta", "query_label", "fasta_a"),
    c("^query")
  )
  reference_column_index <- find_first_matching_column(
    unique_headers,
    c("reference_genome", "reference", "subject_genome", "ref_genome", "ref_fasta", "ref_label", "fasta_b"),
    c("^ref", "^subject")
  )
  if (is.na(query_column_index) || is.na(reference_column_index)) {
    stop(sprintf(
      "Could not identify query and reference columns in '%s' (headers: %s).",
      csv_file_path,
      paste(unique_headers, collapse = ", ")
    ))
  }

  f1_dddh_index <- find_first_matching_column(
    unique_headers,
    c("dddh_d0_in", "f1_dddh", "f1_ddh", "ggdc_dddh_f1", "dddh_f1", "ddh", "dddh"),
    c("^dddh.*d0", "^ddh.*d0", "^f1_dd")
  )
  f1_ci_index <- find_first_matching_column(
    unique_headers,
    c("c_i_d0_in", "model_c_i_d0_in", "f1_model_c_i", "f1_c_i", "f1_ci", "model_c_i", "c_i"),
    c("^(model_)?c_i.*d0", "^f1_(model_)?c_?i")
  )
  f1_dist_index <- find_first_matching_column(
    unique_headers,
    c("distance_d0", "f1_distance", "ggdc_d0", "distance"),
    c("^distance.*d0", "^f1_dist")
  )
  f1_prob70_index <- find_first_matching_column(
    unique_headers,
    c("f1_prob_ddh_70", "f1_prob_dddh_70", "ggdc_prob70_f1", "prob_ddh_70_d0", "prob_ddh_70"),
    c("^f1_prob.*70", "^prob.*70.*(d0|f1)")
  )

  f2_dddh_index <- find_first_matching_column(
    unique_headers,
    c("dddh_d4_in", "f2_dddh", "f2_ddh", "ggdc_dddh_f2", "dddh_f2", "ddh_dup1", "dddh_dup1"),
    c("^dddh.*d4", "^ddh.*d4", "^f2_dd")
  )
  f2_ci_index <- find_first_matching_column(
    unique_headers,
    c("c_i_d4_in", "model_c_i_d4_in", "f2_model_c_i", "f2_c_i", "f2_ci", "model_c_i_dup1", "c_i_dup1"),
    c("^(model_)?c_i.*d4", "^f2_(model_)?c_?i")
  )
  f2_dist_index <- find_first_matching_column(
    unique_headers,
    c("distance_d4", "f2_distance", "ggdc_d4", "distance_dup1"),
    c("^distance.*d4", "^f2_dist")
  )
  f2_prob70_index <- find_first_matching_column(
    unique_headers,
    c("f2_prob_ddh_70", "f2_prob_dddh_70", "ggdc_prob70_f2", "prob_ddh_70_d4", "prob_ddh_70_dup1"),
    c("^f2_prob.*70", "^prob.*70.*(d4|f2)")
  )

  f3_dddh_index <- find_first_matching_column(
    unique_headers,
    c("dddh_d6_in", "f3_dddh", "f3_ddh", "ggdc_dddh_f3", "dddh_f3", "ddh_dup2", "dddh_dup2"),
    c("^dddh.*d6", "^ddh.*d6", "^f3_dd")
  )
  f3_ci_index <- find_first_matching_column(
    unique_headers,
    c("c_i_d6_in", "model_c_i_d6_in", "f3_model_c_i", "f3_c_i", "f3_ci", "model_c_i_dup2", "c_i_dup2"),
    c("^(model_)?c_i.*d6", "^f3_(model_)?c_?i")
  )
  f3_dist_index <- find_first_matching_column(
    unique_headers,
    c("distance_d6", "f3_distance", "ggdc_d6", "distance_dup2"),
    c("^distance.*d6", "^f3_dist")
  )
  f3_prob70_index <- find_first_matching_column(
    unique_headers,
    c("f3_prob_ddh_70", "f3_prob_dddh_70", "ggdc_prob70_f3", "prob_ddh_70_d6", "prob_ddh_70_dup2"),
    c("^f3_prob.*70", "^prob.*70.*(d6|f3)")
  )

  delta_gc_index <- find_first_matching_column(
    unique_headers,
    c("g_c_content_difference_in", "g_c_content_difference", "g_c_difference", "gc_difference", "ggdc_delta_gc", "delta_gc"),
    c("g_?c.*diff")
  )

  extract_confidence_interval_pair <- function(combined_index, low_name, high_name) {
    if (!is.na(combined_index)) {
      return(parse_confidence_interval_bounds(parsed_table[[combined_index]]))
    }
    low_index <- find_first_matching_column(unique_headers, c(low_name))
    high_index <- find_first_matching_column(unique_headers, c(high_name))
    list(
      low = if (!is.na(low_index)) parse_numeric_column(parsed_table[[low_index]]) else rep(NA_real_, nrow(parsed_table)),
      high = if (!is.na(high_index)) parse_numeric_column(parsed_table[[high_index]]) else rep(NA_real_, nrow(parsed_table))
    )
  }

  f1_ci_bounds <- extract_confidence_interval_pair(f1_ci_index, "ggdc_ci_low_f1", "ggdc_ci_high_f1")
  f2_ci_bounds <- extract_confidence_interval_pair(f2_ci_index, "ggdc_ci_low_f2", "ggdc_ci_high_f2")
  f3_ci_bounds <- extract_confidence_interval_pair(f3_ci_index, "ggdc_ci_low_f3", "ggdc_ci_high_f3")

  raw_query_names <- trimws(parsed_table[[query_column_index]])
  raw_reference_names <- trimws(parsed_table[[reference_column_index]])
  non_empty_mask <- nzchar(raw_query_names) & nzchar(raw_reference_names)
  parsed_table <- parsed_table[non_empty_mask]
  if (nrow(parsed_table) == 0L) {
    return(data.table())
  }

  select_numeric_column <- function(column_index) {
    if (is.na(column_index)) {
      rep(NA_real_, nrow(parsed_table))
    } else {
      parse_numeric_column(parsed_table[[column_index]])
    }
  }

  data.table(
    source_file = basename(csv_file_path),
    ggdc_query_raw = raw_query_names[non_empty_mask],
    ggdc_ref_raw = raw_reference_names[non_empty_mask],
    .pair_key = build_canonical_pair_key(raw_query_names[non_empty_mask], raw_reference_names[non_empty_mask]),
    ggdc_d0 = select_numeric_column(f1_dist_index),
    ggdc_dddh_f1 = select_numeric_column(f1_dddh_index),
    ggdc_ci_low_f1 = f1_ci_bounds$low[non_empty_mask],
    ggdc_ci_high_f1 = f1_ci_bounds$high[non_empty_mask],
    ggdc_prob70_f1 = select_numeric_column(f1_prob70_index),
    ggdc_d4 = select_numeric_column(f2_dist_index),
    ggdc_dddh_f2 = select_numeric_column(f2_dddh_index),
    ggdc_ci_low_f2 = f2_ci_bounds$low[non_empty_mask],
    ggdc_ci_high_f2 = f2_ci_bounds$high[non_empty_mask],
    ggdc_prob70_f2 = select_numeric_column(f2_prob70_index),
    ggdc_d6 = select_numeric_column(f3_dist_index),
    ggdc_dddh_f3 = select_numeric_column(f3_dddh_index),
    ggdc_ci_low_f3 = f3_ci_bounds$low[non_empty_mask],
    ggdc_ci_high_f3 = f3_ci_bounds$high[non_empty_mask],
    ggdc_prob70_f3 = select_numeric_column(f3_prob70_index),
    ggdc_delta_gc = select_numeric_column(delta_gc_index)
  )
}

input_csv_files <- character(0)
if (!is.null(cli_options$`ggdc-csv-dir`)) {
  if (!dir.exists(cli_options$`ggdc-csv-dir`)) {
    stop(sprintf("--ggdc-csv-dir does not exist: %s", cli_options$`ggdc-csv-dir`))
  }
  discovered_files <- sort(list.files(
    cli_options$`ggdc-csv-dir`,
    pattern = "\\.(csv|tsv|txt)$",
    full.names = TRUE,
    ignore.case = TRUE
  ))
  input_csv_files <- c(input_csv_files, discovered_files)
}
if (!is.null(cli_options$`ggdc-csvs`)) {
  explicit_files <- trimws(unlist(strsplit(cli_options$`ggdc-csvs`, ",")))
  explicit_files <- explicit_files[nzchar(explicit_files)]
  missing_inputs <- explicit_files[!file.exists(explicit_files)]
  if (length(missing_inputs) > 0L) {
    stop(sprintf("Missing --ggdc-csvs file(s): %s", paste(missing_inputs, collapse = ", ")))
  }
  input_csv_files <- c(input_csv_files, explicit_files)
}
input_csv_files <- unique(input_csv_files)
if (length(input_csv_files) == 0L) {
  stop("No GGDC CSV/TSV files found to ingest.")
}

parsed_ggdc_tables <- lapply(input_csv_files, read_single_ggdc_file)
raw_ggdc_combined <- rbindlist(parsed_ggdc_tables, use.names = TRUE, fill = TRUE)
raw_ggdc_combined <- raw_ggdc_combined[strip_fasta_extension(ggdc_query_raw) != strip_fasta_extension(ggdc_ref_raw)]

if (nrow(raw_ggdc_combined) == 0L) {
  stop("Parsed 0 non-self pairs from input GGDC CSV/TSV files.")
}

# Check duplicate pair disagreements before deduplicating
duplicate_groups <- raw_ggdc_combined[, .N, by = .pair_key][N > 1L]
if (nrow(duplicate_groups) > 0L) {
  for (dup_key in duplicate_groups$.pair_key) {
    duplicate_d4_values <- raw_ggdc_combined[.pair_key == dup_key]$ggdc_d4
    finite_d4_values <- duplicate_d4_values[is.finite(duplicate_d4_values)]
    if (length(finite_d4_values) >= 2L && (max(finite_d4_values) - min(finite_d4_values)) > 1e-3) {
      warning(sprintf(
        "[ingest_ggdc_results.R] Duplicate GGDC rows for '%s' differ on ggdc_d4 (range=%.6f).",
        dup_key,
        max(finite_d4_values) - min(finite_d4_values)
      ))
    }
  }
}

raw_ggdc_combined[, .completeness_score := as.integer(is.finite(ggdc_d4)) +
                    as.integer(is.finite(ggdc_dddh_f2)) +
                    as.integer(is.finite(ggdc_d0)) +
                    as.integer(is.finite(ggdc_d6))]
setorder(raw_ggdc_combined, .pair_key, -.completeness_score)
deduplicated_ggdc <- unique(raw_ggdc_combined, by = ".pair_key")
deduplicated_ggdc[, .completeness_score := NULL]

manifest_table <- fread(cli_options$`manifest-in`)
query_column <- if ("fasta_a" %in% names(manifest_table)) "fasta_a" else "query_fasta"
reference_column <- if ("fasta_b" %in% names(manifest_table)) "fasta_b" else "ref_fasta"

manifest_clean <- data.table(
  .pair_key = build_canonical_pair_key(manifest_table[[query_column]], manifest_table[[reference_column]]),
  query_fasta = as.character(manifest_table[[query_column]]),
  ref_fasta = as.character(manifest_table[[reference_column]]),
  stratum = if ("stratum" %in% names(manifest_table)) as.character(manifest_table$stratum) else "UNSPECIFIED",
  panel_skani_ani = if ("skani_ani" %in% names(manifest_table)) as.numeric(manifest_table$skani_ani) else NA_real_,
  panel_skani_af_min = if ("skani_af_min" %in% names(manifest_table)) as.numeric(manifest_table$skani_af_min) else NA_real_
)
manifest_clean[, pair_label := paste0(
  strip_fasta_extension(query_fasta),
  "__vs__",
  strip_fasta_extension(ref_fasta)
)]
manifest_clean <- unique(manifest_clean, by = ".pair_key")

merged_benchmark <- merge(
  manifest_clean,
  deduplicated_ggdc[, .(
    .pair_key,
    ggdc_d0,
    ggdc_dddh_f1,
    ggdc_ci_low_f1,
    ggdc_ci_high_f1,
    ggdc_prob70_f1,
    ggdc_d4,
    ggdc_dddh_f2,
    ggdc_ci_low_f2,
    ggdc_ci_high_f2,
    ggdc_prob70_f2,
    ggdc_d6,
    ggdc_dddh_f3,
    ggdc_ci_low_f3,
    ggdc_ci_high_f3,
    ggdc_prob70_f3,
    ggdc_delta_gc
  )],
  by = ".pair_key",
  all.x = TRUE,
  sort = FALSE
)

if (!is.null(cli_options$`local-tsv`)) {
  if (!file.exists(cli_options$`local-tsv`)) {
    stop(sprintf("Missing --local-tsv file: %s", cli_options$`local-tsv`))
  }
  local_table <- fread(cli_options$`local-tsv`)
  local_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
  local_dedup <- unique(local_table, by = ".pair_key")
  merged_benchmark <- merge(
    merged_benchmark,
    local_dedup[, .(
      .pair_key,
      pair_id,
      local_baseline_d0 = d0,
      local_baseline_d4 = d4,
      local_baseline_d6 = d6,
      local_delta_gc = delta_gc,
      local_mean_cov = mean_cov,
      local_qc_flags = qc_flags
    )],
    by = ".pair_key",
    all.x = TRUE,
    sort = FALSE
  )
  if (any(is.na(merged_benchmark$pair_id) | !nzchar(merged_benchmark$pair_id))) {
    merged_benchmark[, pair_id := NULL]
  }
}

matched_mask <- is.finite(merged_benchmark$ggdc_d4) & is.finite(merged_benchmark$ggdc_dddh_f2)
matched_count <- sum(matched_mask)
total_manifest_count <- nrow(merged_benchmark)
missing_rows <- merged_benchmark[!matched_mask]
unmatched_ggdc_rows <- deduplicated_ggdc[!.pair_key %in% manifest_clean$.pair_key]

merged_benchmark[, .pair_key := NULL]
output_benchmark_table <- if (isTRUE(cli_options$`matched-only`)) {
  merged_benchmark[matched_mask]
} else {
  merged_benchmark
}
dir.create(dirname(cli_options$`out-tsv`), recursive = TRUE, showWarnings = FALSE)
fwrite(output_benchmark_table, cli_options$`out-tsv`, sep = "\t", na = "NA", quote = FALSE)

cat(sprintf(
  "[ingest_ggdc_results.R] Manifest pairs: %d | Matched GGDC (d4+f2): %d | Written: %d | Missing: %d | Extra unmatched GGDC rows: %d -> %s\n",
  total_manifest_count,
  matched_count,
  nrow(output_benchmark_table),
  nrow(missing_rows),
  nrow(unmatched_ggdc_rows),
  cli_options$`out-tsv`
))

if (!is.null(cli_options$`report-json`)) {
  report_payload <- list(
    ggdc_files_ingested = basename(input_csv_files),
    total_manifest_pairs = total_manifest_count,
    matched_manifest_pairs = matched_count,
    written_rows = nrow(output_benchmark_table),
    missing_manifest_pairs = nrow(missing_rows),
    extra_unmatched_ggdc_pairs = nrow(unmatched_ggdc_rows),
    missing_pair_labels = as.list(missing_rows$pair_label),
    extra_ggdc_pair_labels = as.list(paste0(
      strip_fasta_extension(unmatched_ggdc_rows$ggdc_query_raw),
      "__vs__",
      strip_fasta_extension(unmatched_ggdc_rows$ggdc_ref_raw)
    ))
  )
  dir.create(dirname(cli_options$`report-json`), recursive = TRUE, showWarnings = FALSE)
  write_json(report_payload, cli_options$`report-json`, auto_unbox = TRUE, pretty = TRUE)
}

if (isTRUE(cli_options$`require-complete`) && nrow(missing_rows) > 0L) {
  stop(sprintf(
    "--require-complete failed: %d manifest pair(s) missing GGDC d4/f2 values: %s",
    nrow(missing_rows),
    paste(missing_rows$pair_label, collapse = ", ")
  ))
}
