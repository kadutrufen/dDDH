#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
})

option_spec_list <- list(
  make_option("--ggdc-csv-dir", type = "character", default = "04_results/ggdc_holdout_results",
              help = "Directory containing returned GGDC 3.0 holdout CSV/TSV files"),
  make_option("--manifest-in", type = "character", default = "01_data/ggdc_benchmark/holdout_external_manifest.tsv",
              help = "Pre-registered external holdout manifest TSV"),
  make_option("--local-tsv", type = "character", default = "01_data/ggdc_benchmark/holdout_external_local_predictions.tsv",
              help = "Frozen native Rust pre-registered predictions TSV (zero refitting)"),
  make_option("--train-manifest", type = "character", default = "01_data/ggdc_benchmark/milestone2_n56_manifest.tsv",
              help = "Training manifest TSV verified for strict zero-overlap out-of-sample integrity"),
  make_option("--out-dir", type = "character", default = "04_results/ggdc_holdout_evaluation",
              help = "Output evaluation directory [default: %default]"),
  make_option("--allow-partial", action = "store_true", default = FALSE,
              help = "Allow scoring when only a subset of holdout CSVs has returned")
)

parsed_args <- parse_args(OptionParser(option_list = option_spec_list))

resolve_self_dir <- function() {
  cmd_args_all <- commandArgs(trailingOnly = FALSE)
  file_flag_matches <- grep("^--file=", cmd_args_all, value = TRUE)
  if (length(file_flag_matches) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_flag_matches[1L]))))
  }
  "02_scripts/R"
}

strip_fasta_extension <- function(input_paths) {
  base_names <- basename(trimws(as.character(input_paths)))
  sub("\\.(fa|fna|fasta|fas)(\\.gz)?$", "", base_names, ignore.case = TRUE)
}

normalize_isolate_key <- function(fasta_filename) {
  clean_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(trimws(as.character(fasta_filename))))
  if (grepl("^GC[FA]_", clean_stem)) {
    return(sub("^(GC[FA]_[0-9]+\\.[0-9]+).*$", "\\1", clean_stem))
  }
  prefix_token <- sub("_.*$", "", clean_stem)
  sub("^((?:P|UV)[0-9]+)[a-z]$", "\\1", prefix_token)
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

build_isolate_pair_key <- function(query_paths, reference_paths) {
  iso_query <- vapply(query_paths, normalize_isolate_key, character(1))
  iso_reference <- vapply(reference_paths, normalize_isolate_key, character(1))
  ifelse(
    iso_query <= iso_reference,
    paste0(iso_query, "||", iso_reference),
    paste0(iso_reference, "||", iso_query)
  )
}

compute_agreement_metrics <- function(raw_observed, raw_predicted, metric_label) {
  valid_mask <- is.finite(raw_observed) & is.finite(raw_predicted)
  valid_count <- sum(valid_mask)
  if (valid_count == 0L) {
    return(list(metric = metric_label, n_pairs = 0L, note = "No finite observations"))
  }
  observed_values <- raw_observed[valid_mask]
  predicted_values <- raw_predicted[valid_mask]
  differences <- predicted_values - observed_values
  mean_bias <- mean(differences)
  diff_std_dev <- if (valid_count >= 2L) stats::sd(differences) else NA_real_
  pearson_corr <- if (valid_count >= 2L) suppressWarnings(stats::cor(observed_values, predicted_values, method = "pearson")) else NA_real_
  spearman_corr <- if (valid_count >= 2L) suppressWarnings(stats::cor(observed_values, predicted_values, method = "spearman")) else NA_real_
  list(
    metric = metric_label,
    n_pairs = valid_count,
    pearson_r = pearson_corr,
    spearman_rho = spearman_corr,
    mae = mean(abs(differences)),
    rmse = sqrt(mean(differences^2)),
    max_abs_err = max(abs(differences)),
    bland_altman_bias = mean_bias,
    bland_altman_loa_low = if (is.finite(diff_std_dev)) mean_bias - 1.96 * diff_std_dev else NA_real_,
    bland_altman_loa_high = if (is.finite(diff_std_dev)) mean_bias + 1.96 * diff_std_dev else NA_real_
  )
}

compute_ci_evaluation <- function(pred_point, pred_low, pred_high, obs_point, obs_low, obs_high, formula_label) {
  valid_mask <- is.finite(pred_low) & is.finite(pred_high) & is.finite(obs_point) & is.finite(obs_low) & is.finite(obs_high)
  valid_count <- sum(valid_mask)
  if (valid_count == 0L) {
    return(list(formula = formula_label, n_pairs = 0L))
  }
  low_abs_err <- abs(pred_low[valid_mask] - obs_low[valid_mask])
  high_abs_err <- abs(pred_high[valid_mask] - obs_high[valid_mask])
  pred_widths <- pred_high[valid_mask] - pred_low[valid_mask]
  obs_widths <- obs_high[valid_mask] - obs_low[valid_mask]
  covered_obs_point <- (obs_point[valid_mask] >= pred_low[valid_mask]) & (obs_point[valid_mask] <= pred_high[valid_mask])
  interval_overlaps <- pmax(pred_low[valid_mask], obs_low[valid_mask]) <= pmin(pred_high[valid_mask], obs_high[valid_mask])
  list(
    formula = formula_label,
    n_pairs = valid_count,
    ci_low_mae = mean(low_abs_err),
    ci_high_mae = mean(high_abs_err),
    mean_pred_width = mean(pred_widths),
    mean_ggdc_width = mean(obs_widths),
    empirical_coverage_pct = 100.0 * mean(covered_obs_point),
    ci_interval_overlap_pct = 100.0 * mean(interval_overlaps)
  )
}

compute_cutoff_concordance <- function(raw_observed_pct, raw_predicted_pct, threshold_pct, grey_low = NULL, grey_high = NULL) {
  valid_mask <- is.finite(raw_observed_pct) & is.finite(raw_predicted_pct)
  valid_count <- sum(valid_mask)
  if (valid_count == 0L) {
    return(list(cutoff_pct = threshold_pct, n_pairs = 0L))
  }
  observed_pct <- raw_observed_pct[valid_mask]
  predicted_pct <- raw_predicted_pct[valid_mask]
  observed_positive <- observed_pct >= threshold_pct
  predicted_positive <- predicted_pct >= threshold_pct

  true_pos_count <- sum(observed_positive & predicted_positive)
  true_neg_count <- sum(!observed_positive & !predicted_positive)
  false_pos_count <- sum(!observed_positive & predicted_positive)
  false_neg_count <- sum(observed_positive & !predicted_positive)
  accuracy_val <- (true_pos_count + true_neg_count) / valid_count
  expected_agree <- (
    (true_pos_count + false_pos_count) * (true_pos_count + false_neg_count) +
      (false_neg_count + true_neg_count) * (false_pos_count + true_neg_count)
  ) / (valid_count^2)
  kappa_val <- if (expected_agree < 1.0) (accuracy_val - expected_agree) / (1.0 - expected_agree) else 1.0

  concordance_summary <- list(
    cutoff_pct = threshold_pct,
    n_pairs = valid_count,
    tp = true_pos_count,
    tn = true_neg_count,
    fp = false_pos_count,
    fn = false_neg_count,
    concordance = accuracy_val,
    sensitivity = if ((true_pos_count + false_neg_count) > 0L) true_pos_count / (true_pos_count + false_neg_count) else NA_real_,
    specificity = if ((true_neg_count + false_pos_count) > 0L) true_neg_count / (true_neg_count + false_pos_count) else NA_real_,
    cohens_kappa = kappa_val
  )
  if (!is.null(grey_low) && !is.null(grey_high)) {
    non_grey_mask <- (observed_pct < grey_low) | (observed_pct > grey_high)
    if (sum(non_grey_mask) > 0L) {
      concordance_summary$non_grey_n <- sum(non_grey_mask)
      concordance_summary$non_grey_concordance <- mean(
        (observed_pct[non_grey_mask] >= threshold_pct) == (predicted_pct[non_grey_mask] >= threshold_pct)
      )
    }
  }
  concordance_summary
}

evaluate_subset_metrics <- function(merged_subset_dt, subset_label) {
  list(
    subset = subset_label,
    n_pairs = nrow(merged_subset_dt),
    stage_a_distances = list(
      d0 = compute_agreement_metrics(merged_subset_dt$ggdc_d0, merged_subset_dt$d0, "d0"),
      d4 = compute_agreement_metrics(merged_subset_dt$ggdc_d4, merged_subset_dt$d4, "d4"),
      d6 = compute_agreement_metrics(merged_subset_dt$ggdc_d6, merged_subset_dt$d6, "d6")
    ),
    stage_b_dddh = list(
      f1 = compute_agreement_metrics(merged_subset_dt$ggdc_dddh_f1, merged_subset_dt$dddh_f1_pct, "dddh_f1_pct"),
      f2 = compute_agreement_metrics(merged_subset_dt$ggdc_dddh_f2, merged_subset_dt$dddh_f2_pct, "dddh_f2_pct"),
      f3 = compute_agreement_metrics(merged_subset_dt$ggdc_dddh_f3, merged_subset_dt$dddh_f3_pct, "dddh_f3_pct")
    ),
    model_ci = list(
      f1 = compute_ci_evaluation(
        merged_subset_dt$dddh_f1_pct, merged_subset_dt$dddh_f1_ci_low, merged_subset_dt$dddh_f1_ci_high,
        merged_subset_dt$ggdc_dddh_f1, merged_subset_dt$ggdc_ci_low_f1, merged_subset_dt$ggdc_ci_high_f1,
        "f1"
      ),
      f2 = compute_ci_evaluation(
        merged_subset_dt$dddh_f2_pct, merged_subset_dt$dddh_f2_ci_low, merged_subset_dt$dddh_f2_ci_high,
        merged_subset_dt$ggdc_dddh_f2, merged_subset_dt$ggdc_ci_low_f2, merged_subset_dt$ggdc_ci_high_f2,
        "f2"
      ),
      f3 = compute_ci_evaluation(
        merged_subset_dt$dddh_f3_pct, merged_subset_dt$dddh_f3_ci_low, merged_subset_dt$dddh_f3_ci_high,
        merged_subset_dt$ggdc_dddh_f3, merged_subset_dt$ggdc_ci_low_f3, merged_subset_dt$ggdc_ci_high_f3,
        "f3"
      )
    ),
    prob_ge_70_f2 = compute_agreement_metrics(
      merged_subset_dt$ggdc_prob70_f2, merged_subset_dt$prob_dddh_ge_70_f2, "prob_dddh_ge_70_f2"
    ),
    cutoff_70 = compute_cutoff_concordance(
      merged_subset_dt$ggdc_dddh_f2, merged_subset_dt$dddh_f2_pct, 70.0, grey_low = 67.0, grey_high = 73.0
    ),
    cutoff_79 = compute_cutoff_concordance(
      merged_subset_dt$ggdc_dddh_f2, merged_subset_dt$dddh_f2_pct, 79.0
    )
  )
}

if (!file.exists(parsed_args$`manifest-in`)) stop("Missing --manifest-in: ", parsed_args$`manifest-in`)
if (!file.exists(parsed_args$`local-tsv`)) stop("Missing --local-tsv: ", parsed_args$`local-tsv`)
if (!file.exists(parsed_args$`train-manifest`)) stop("Missing --train-manifest: ", parsed_args$`train-manifest`)
if (!dir.exists(parsed_args$`ggdc-csv-dir`)) {
  stop("Missing --ggdc-csv-dir: ", parsed_args$`ggdc-csv-dir`,
       " (drop returned GGDC 3.0 holdout CSV files here before evaluating)")
}

csv_candidates <- list.files(
  parsed_args$`ggdc-csv-dir`,
  pattern = "\\.(csv|tsv|txt)$",
  full.names = TRUE,
  recursive = TRUE,
  ignore.case = TRUE
)
if (length(csv_candidates) == 0L) {
  stop("No GGDC 3.0 result CSV/TSV files found in ", parsed_args$`ggdc-csv-dir`,
       ". Upload the star hubs in 04_results/ggdc_holdout_bundles/ and place the returned CSVs there.")
}

holdout_manifest_dt <- fread(parsed_args$`manifest-in`)
train_manifest_dt <- fread(parsed_args$`train-manifest`)
local_pred_dt <- fread(parsed_args$`local-tsv`)

holdout_col_a <- if ("fasta_a" %in% names(holdout_manifest_dt)) "fasta_a" else "query_fasta"
holdout_col_b <- if ("fasta_b" %in% names(holdout_manifest_dt)) "fasta_b" else "ref_fasta"
train_col_a <- if ("fasta_a" %in% names(train_manifest_dt)) "fasta_a" else "query_fasta"
train_col_b <- if ("fasta_b" %in% names(train_manifest_dt)) "fasta_b" else "ref_fasta"

holdout_stem_keys <- build_canonical_pair_key(holdout_manifest_dt[[holdout_col_a]], holdout_manifest_dt[[holdout_col_b]])
train_stem_keys <- build_canonical_pair_key(train_manifest_dt[[train_col_a]], train_manifest_dt[[train_col_b]])
holdout_iso_keys <- build_isolate_pair_key(holdout_manifest_dt[[holdout_col_a]], holdout_manifest_dt[[holdout_col_b]])
train_iso_keys <- build_isolate_pair_key(train_manifest_dt[[train_col_a]], train_manifest_dt[[train_col_b]])

stem_overlap_count <- length(intersect(holdout_stem_keys, train_stem_keys))
iso_overlap_count <- length(intersect(holdout_iso_keys, train_iso_keys))
if (stem_overlap_count > 0L || iso_overlap_count > 0L) {
  stop(sprintf(
    "Out-of-sample leakage check failed: %d stem pair overlap and %d isolate-key pair overlap with training manifest %s",
    stem_overlap_count, iso_overlap_count, parsed_args$`train-manifest`
  ))
}

required_local_cols <- c(
  "d0", "d4", "d6",
  "dddh_f1_pct", "dddh_f2_pct", "dddh_f3_pct",
  "dddh_f2_ci_low", "dddh_f2_ci_high", "prob_dddh_ge_70_f2",
  "calibration_status"
)
missing_local_cols <- setdiff(required_local_cols, names(local_pred_dt))
if (length(missing_local_cols) > 0L) {
  stop("Local predictions TSV missing calibrated columns: ", paste(missing_local_cols, collapse = ", "))
}
ok_local_rows <- local_pred_dt[is.finite(dddh_f2_pct)]
if (nrow(ok_local_rows) == 0L || any(ok_local_rows$calibration_status != "GGDC3_VALIDATED_N56")) {
  stop("Strict out-of-sample check failed: expected frozen calibration_status == 'GGDC3_VALIDATED_N56' for all predicted holdout rows")
}

dir.create(parsed_args$`out-dir`, recursive = TRUE, showWarnings = FALSE)
ingested_ggdc_path <- file.path(parsed_args$`out-dir`, "holdout_ingested_ggdc.tsv")
ingest_report_path <- file.path(parsed_args$`out-dir`, "holdout_ingestion_report.json")
ingest_script_path <- file.path(resolve_self_dir(), "ingest_ggdc_results.R")
if (!file.exists(ingest_script_path)) {
  stop("Could not locate ingest_ggdc_results.R at ", ingest_script_path)
}

ingest_args <- c(
  ingest_script_path,
  "--ggdc-csv-dir", parsed_args$`ggdc-csv-dir`,
  "--manifest-in", parsed_args$`manifest-in`,
  "--out-tsv", ingested_ggdc_path,
  "--report-json", ingest_report_path,
  if (isTRUE(parsed_args$`allow-partial`)) "--matched-only" else "--require-complete"
)
ingest_status <- system2("Rscript", args = ingest_args)
if (!identical(ingest_status, 0L)) {
  stop("ingest_ggdc_results.R failed with exit status ", ingest_status)
}

ggdc_ingested_dt <- fread(ingested_ggdc_path)
ggdc_col_a <- if ("query_fasta" %in% names(ggdc_ingested_dt)) "query_fasta" else "fasta_a"
ggdc_col_b <- if ("ref_fasta" %in% names(ggdc_ingested_dt)) "ref_fasta" else "fasta_b"
ggdc_ingested_dt[, pair_key := build_canonical_pair_key(.SD[[1L]], .SD[[2L]]), .SDcols = c(ggdc_col_a, ggdc_col_b)]

local_col_a <- if ("query_label" %in% names(local_pred_dt)) "query_label" else if ("fasta_a" %in% names(local_pred_dt)) "fasta_a" else "query_fasta"
local_col_b <- if ("ref_label" %in% names(local_pred_dt)) "ref_label" else if ("fasta_b" %in% names(local_pred_dt)) "fasta_b" else "ref_fasta"
local_pred_dt[, pair_key := build_canonical_pair_key(.SD[[1L]], .SD[[2L]]), .SDcols = c(local_col_a, local_col_b)]
local_dedup_dt <- local_pred_dt[!duplicated(pair_key)]

merged_dt <- merge(ggdc_ingested_dt, local_dedup_dt, by = "pair_key", all = FALSE, suffixes = c("_ggdc", "_local"))
if (nrow(merged_dt) == 0L) {
  stop("Zero overlapping canonical pairs after joining ingested GGDC holdout rows with local predictions")
}
if (!isTRUE(parsed_args$`allow-partial`) && nrow(merged_dt) != nrow(holdout_manifest_dt)) {
  stop(sprintf(
    "Complete holdout evaluation requires %d pairs, matched only %d (pass --allow-partial to score subset)",
    nrow(holdout_manifest_dt), nrow(merged_dt)
  ))
}

overall_metrics <- evaluate_subset_metrics(merged_dt, "overall_holdout")
boundary_60_80_dt <- merged_dt[is.finite(ggdc_dddh_f2) & ggdc_dddh_f2 >= 60.0 & ggdc_dddh_f2 <= 80.0]
boundary_60_80_metrics <- evaluate_subset_metrics(boundary_60_80_dt, "species_boundary_60_to_80")

pair_comp_path <- file.path(parsed_args$`out-dir`, "holdout_pair_comparison.tsv")
summary_json_path <- file.path(parsed_args$`out-dir`, "holdout_evaluation_summary.json")
report_md_path <- file.path(parsed_args$`out-dir`, "holdout_evaluation_report.md")

fwrite(merged_dt, pair_comp_path, sep = "\t")

evaluation_payload <- list(
  training_overlap_pairs = stem_overlap_count,
  isolate_overlap_pairs = iso_overlap_count,
  refit_performed = FALSE,
  calibration_status_verified = "GGDC3_VALIDATED_N56",
  manifest_pairs = nrow(holdout_manifest_dt),
  matched_pairs = nrow(merged_dt),
  species_boundary_60_to_80_pairs = nrow(boundary_60_80_dt),
  overall = overall_metrics,
  species_boundary_60_to_80 = boundary_60_80_metrics
)
write_json(evaluation_payload, summary_json_path, auto_unbox = TRUE, pretty = TRUE)

format_opt_num <- function(num_val, digits_count = 4L) {
  if (is.null(num_val) || length(num_val) == 0L || !is.finite(num_val)) {
    return("NA")
  }
  formatC(num_val, digits = digits_count, format = "f")
}

report_lines <- c(
  "# External Out-of-Sample Holdout Evaluation (`GGDC3_VALIDATED_N56`)",
  "",
  sprintf("- **Manifest pairs:** %d | **Matched pairs:** %d | **60%%–80%% GGDC F2 boundary subset:** %d",
          nrow(holdout_manifest_dt), nrow(merged_dt), nrow(boundary_60_80_dt)),
  sprintf("- **Training overlap (`milestone2_n56`):** %d pairs (stem), %d pairs (isolate key)",
          stem_overlap_count, iso_overlap_count),
  "- **Refit performed:** `FALSE` (strict zero-refit out-of-sample verification of frozen `GGDC3_VALIDATED_N56`)",
  "",
  "## Stage A & Stage B Agreement (Overall vs. 60%–80% Boundary)",
  "",
  "| Metric | Overall (`n`) | Overall `r` | Overall MAE | Overall RMSE | Overall Max Err | Overall 95% LoA | Boundary 60–80% (`n`) | Boundary MAE |",
  "|---|---:|---:|---:|---:|---:|---|---:|---:|",
  sprintf("| `d0` | %d | %s | %s | %s | %s | [%s, %s] | %d | %s |",
          overall_metrics$stage_a_distances$d0$n_pairs,
          format_opt_num(overall_metrics$stage_a_distances$d0$pearson_r, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d0$mae, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d0$rmse, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d0$max_abs_err, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d0$bland_altman_loa_low, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d0$bland_altman_loa_high, 5L),
          boundary_60_80_metrics$stage_a_distances$d0$n_pairs,
          format_opt_num(boundary_60_80_metrics$stage_a_distances$d0$mae, 5L)),
  sprintf("| `d4` | %d | %s | %s | %s | %s | [%s, %s] | %d | %s |",
          overall_metrics$stage_a_distances$d4$n_pairs,
          format_opt_num(overall_metrics$stage_a_distances$d4$pearson_r, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d4$mae, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d4$rmse, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d4$max_abs_err, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d4$bland_altman_loa_low, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d4$bland_altman_loa_high, 5L),
          boundary_60_80_metrics$stage_a_distances$d4$n_pairs,
          format_opt_num(boundary_60_80_metrics$stage_a_distances$d4$mae, 5L)),
  sprintf("| `d6` | %d | %s | %s | %s | %s | [%s, %s] | %d | %s |",
          overall_metrics$stage_a_distances$d6$n_pairs,
          format_opt_num(overall_metrics$stage_a_distances$d6$pearson_r, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d6$mae, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d6$rmse, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d6$max_abs_err, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d6$bland_altman_loa_low, 5L),
          format_opt_num(overall_metrics$stage_a_distances$d6$bland_altman_loa_high, 5L),
          boundary_60_80_metrics$stage_a_distances$d6$n_pairs,
          format_opt_num(boundary_60_80_metrics$stage_a_distances$d6$mae, 5L)),
  sprintf("| `dddh_f1_pct` | %d | %s | %s pp | %s pp | %s pp | [%s, %s] | %d | %s pp |",
          overall_metrics$stage_b_dddh$f1$n_pairs,
          format_opt_num(overall_metrics$stage_b_dddh$f1$pearson_r, 4L),
          format_opt_num(overall_metrics$stage_b_dddh$f1$mae, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f1$rmse, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f1$max_abs_err, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f1$bland_altman_loa_low, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f1$bland_altman_loa_high, 3L),
          boundary_60_80_metrics$stage_b_dddh$f1$n_pairs,
          format_opt_num(boundary_60_80_metrics$stage_b_dddh$f1$mae, 3L)),
  sprintf("| `dddh_f2_pct` (primary) | %d | %s | %s pp | %s pp | %s pp | [%s, %s] | %d | %s pp |",
          overall_metrics$stage_b_dddh$f2$n_pairs,
          format_opt_num(overall_metrics$stage_b_dddh$f2$pearson_r, 4L),
          format_opt_num(overall_metrics$stage_b_dddh$f2$mae, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f2$rmse, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f2$max_abs_err, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f2$bland_altman_loa_low, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f2$bland_altman_loa_high, 3L),
          boundary_60_80_metrics$stage_b_dddh$f2$n_pairs,
          format_opt_num(boundary_60_80_metrics$stage_b_dddh$f2$mae, 3L)),
  sprintf("| `dddh_f3_pct` | %d | %s | %s pp | %s pp | %s pp | [%s, %s] | %d | %s pp |",
          overall_metrics$stage_b_dddh$f3$n_pairs,
          format_opt_num(overall_metrics$stage_b_dddh$f3$pearson_r, 4L),
          format_opt_num(overall_metrics$stage_b_dddh$f3$mae, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f3$rmse, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f3$max_abs_err, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f3$bland_altman_loa_low, 3L),
          format_opt_num(overall_metrics$stage_b_dddh$f3$bland_altman_loa_high, 3L),
          boundary_60_80_metrics$stage_b_dddh$f3$n_pairs,
          format_opt_num(boundary_60_80_metrics$stage_b_dddh$f3$mae, 3L)),
  "",
  "## Formula 2 Uncertainty, Probability & Decision Concordance",
  "",
  sprintf("- **Model C.I. (F2):** `ci_low` MAE = %s pp | `ci_high` MAE = %s pp | Empirical GGDC F2 coverage inside local CI = %s%%",
          format_opt_num(overall_metrics$model_ci$f2$ci_low_mae, 3L),
          format_opt_num(overall_metrics$model_ci$f2$ci_high_mae, 3L),
          format_opt_num(overall_metrics$model_ci$f2$empirical_coverage_pct, 1L)),
  sprintf("- **`Prob(DDH >= 70%%)` (F2):** MAE = %s pp | RMSE = %s pp | Pearson `r` = %s",
          format_opt_num(overall_metrics$prob_ge_70_f2$mae, 3L),
          format_opt_num(overall_metrics$prob_ge_70_f2$rmse, 3L),
          format_opt_num(overall_metrics$prob_ge_70_f2$pearson_r, 4L)),
  sprintf("- **70%% Species Boundary Concordance:** %s%% (Kappa = %s, TP=%d TN=%d FP=%d FN=%d) | Non-grey `[<67%%, >73%%]`: %s%%",
          format_opt_num(100.0 * overall_metrics$cutoff_70$concordance, 2L),
          format_opt_num(overall_metrics$cutoff_70$cohens_kappa, 4L),
          overall_metrics$cutoff_70$tp, overall_metrics$cutoff_70$tn,
          overall_metrics$cutoff_70$fp, overall_metrics$cutoff_70$fn,
          format_opt_num(100.0 * overall_metrics$cutoff_70$non_grey_concordance, 2L)),
  sprintf("- **79%% Subspecies Boundary Concordance:** %s%% (Kappa = %s, TP=%d TN=%d FP=%d FN=%d)",
          format_opt_num(100.0 * overall_metrics$cutoff_79$concordance, 2L),
          format_opt_num(overall_metrics$cutoff_79$cohens_kappa, 4L),
          overall_metrics$cutoff_79$tp, overall_metrics$cutoff_79$tn,
          overall_metrics$cutoff_79$fp, overall_metrics$cutoff_79$fn)
)
writeLines(report_lines, report_md_path)

message(sprintf(
  "[evaluate_external_holdout.R] Scored %d matched holdout pairs (0 training overlap, 0 refitting): d4 MAE=%.5f | F2 dDDH MAE=%.3f pp | CI coverage=%.1f%% | 70%% conc=%.2f%%",
  nrow(merged_dt),
  overall_metrics$stage_a_distances$d4$mae,
  overall_metrics$stage_b_dddh$f2$mae,
  overall_metrics$model_ci$f2$empirical_coverage_pct,
  100.0 * overall_metrics$cutoff_70$concordance
))
