#!/usr/bin/env Rscript
# validate_benchmark.R — Separate Stage A (Distance Agreement) and Stage B (Prediction Agreement)
# validation against GGDC 3.0 benchmark outputs, plus optional skani prefilter recall sweep.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

option_list <- list(
  make_option("--local-tsv", type = "character", default = NULL,
              help = "Local dddh-core (or calibrated) TSV"),
  make_option("--benchmark-tsv", type = "character", default = NULL,
              help = "GGDC 3.0 reference TSV/CSV"),
  make_option("--skani-tsv", type = "character", default = NULL,
              help = "Optional skani ANI TSV (cols: query_label, ref_label, skani_ani)"),
  make_option("--out-dir", type = "character", default = "04_results/validation",
              help = "Output directory for summary JSON, MD report, and plots [default: %default]")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (is.null(cli_options$`local-tsv`) || is.null(cli_options$`benchmark-tsv`)) {
  stop("Both --local-tsv and --benchmark-tsv are required.")
}

strip_fasta_extension <- function(input_paths) {
  base_names <- basename(as.character(input_paths))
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

compute_agreement_metrics <- function(raw_observed, raw_predicted, metric_label) {
  valid_mask <- is.finite(raw_observed) & is.finite(raw_predicted)
  valid_count <- sum(valid_mask)
  if (valid_count < 2L) {
    return(list(metric = metric_label, n = valid_count, note = "Insufficient finite observations"))
  }
  observed_values <- raw_observed[valid_mask]
  predicted_values <- raw_predicted[valid_mask]
  differences <- predicted_values - observed_values
  mean_bias <- mean(differences)
  difference_std_dev <- sd(differences)
  list(
    metric = metric_label,
    n = valid_count,
    pearson_r = suppressWarnings(cor(observed_values, predicted_values, method = "pearson")),
    spearman_rho = suppressWarnings(cor(observed_values, predicted_values, method = "spearman")),
    mae = mean(abs(differences)),
    rmse = sqrt(mean(differences^2)),
    max_abs_err = max(abs(differences)),
    bland_altman_bias = mean_bias,
    bland_altman_loa_low = mean_bias - 1.96 * difference_std_dev,
    bland_altman_loa_high = mean_bias + 1.96 * difference_std_dev
  )
}

compute_cutoff_concordance <- function(raw_observed_pct, raw_predicted_pct, threshold_pct, grey_low = NULL, grey_high = NULL) {
  valid_mask <- is.finite(raw_observed_pct) & is.finite(raw_predicted_pct)
  if (sum(valid_mask) == 0L) return(NULL)
  observed_pct <- raw_observed_pct[valid_mask]
  predicted_pct <- raw_predicted_pct[valid_mask]
  observed_positive <- observed_pct >= threshold_pct
  predicted_positive <- predicted_pct >= threshold_pct

  true_positives <- sum(observed_positive & predicted_positive)
  true_negatives <- sum(!observed_positive & !predicted_positive)
  false_positives <- sum(!observed_positive & predicted_positive)
  false_negatives <- sum(observed_positive & !predicted_positive)
  total_pairs <- length(observed_pct)
  accuracy <- (true_positives + true_negatives) / total_pairs
  expected_agreement <- (
    (true_positives + false_positives) * (true_positives + false_negatives) +
      (false_negatives + true_negatives) * (false_positives + true_negatives)
  ) / (total_pairs^2)
  cohens_kappa <- if (expected_agreement < 1.0) {
    (accuracy - expected_agreement) / (1.0 - expected_agreement)
  } else 1.0

  concordance_summary <- list(
    cutoff_pct = threshold_pct,
    n = total_pairs,
    tp = true_positives,
    tn = true_negatives,
    fp = false_positives,
    fn = false_negatives,
    concordance = accuracy,
    sensitivity = if ((true_positives + false_negatives) > 0) {
      true_positives / (true_positives + false_negatives)
    } else NA_real_,
    specificity = if ((true_negatives + false_positives) > 0) {
      true_negatives / (true_negatives + false_positives)
    } else NA_real_,
    cohens_kappa = cohens_kappa
  )

  if (!is.null(grey_low) && !is.null(grey_high)) {
    non_grey_mask <- (observed_pct < grey_low) | (observed_pct > grey_high)
    if (sum(non_grey_mask) > 0L) {
      concordance_summary$non_grey_n <- sum(non_grey_mask)
      concordance_summary$non_grey_concordance <- mean(
        (observed_pct[non_grey_mask] >= threshold_pct) ==
          (predicted_pct[non_grey_mask] >= threshold_pct)
      )
    }
  }
  concordance_summary
}

local_pair_table <- fread(cli_options$`local-tsv`)
benchmark_table <- fread(cli_options$`benchmark-tsv`)

if ("pair_id" %in% names(benchmark_table) && "pair_id" %in% names(local_pair_table)) {
  joined_table <- merge(
    local_pair_table,
    benchmark_table,
    by = "pair_id",
    suffixes = c("", "_ggdc")
  )
} else {
  local_pair_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
  query_column_name <- if ("query_fasta" %in% names(benchmark_table)) "query_fasta" else "query_label"
  reference_column_name <- if ("ref_fasta" %in% names(benchmark_table)) "ref_fasta" else "ref_label"
  benchmark_table[, .pair_key := build_canonical_pair_key(get(query_column_name), get(reference_column_name))]
  joined_table <- merge(
    local_pair_table,
    benchmark_table,
    by = ".pair_key",
    suffixes = c("", "_ggdc")
  )
}

if (nrow(joined_table) == 0L) {
  stop("Zero pairs matched between --local-tsv and --benchmark-tsv.")
}

dir.create(cli_options$`out-dir`, recursive = TRUE, showWarnings = FALSE)

# Stage A: Distance Agreement
stage_a_summary <- list(
  d0 = if ("ggdc_d0" %in% names(joined_table)) {
    compute_agreement_metrics(joined_table$ggdc_d0, joined_table$d0, "d0")
  } else NULL,
  d4 = if ("ggdc_d4" %in% names(joined_table)) {
    compute_agreement_metrics(joined_table$ggdc_d4, joined_table$d4, "d4")
  } else NULL,
  d6 = if ("ggdc_d6" %in% names(joined_table)) {
    compute_agreement_metrics(joined_table$ggdc_d6, joined_table$d6, "d6")
  } else NULL,
  delta_gc = if ("ggdc_delta_gc" %in% names(joined_table)) {
    compute_agreement_metrics(joined_table$ggdc_delta_gc, joined_table$delta_gc, "delta_gc")
  } else NULL
)

# Stage B: Prediction Agreement (only if calibrated predictions exist)
stage_b_summary <- list(available = FALSE)
if ("dddh_f2_pct" %in% names(joined_table) &&
    any(is.finite(joined_table$dddh_f2_pct)) &&
    "ggdc_dddh_f2" %in% names(joined_table)) {
  stage_b_summary$available <- TRUE
  stage_b_summary$f2_dddh <- compute_agreement_metrics(
    joined_table$ggdc_dddh_f2,
    joined_table$dddh_f2_pct,
    "dddh_f2_pct"
  )
  stage_b_summary$species_70 <- compute_cutoff_concordance(
    joined_table$ggdc_dddh_f2,
    joined_table$dddh_f2_pct,
    70.0,
    65.0,
    75.0
  )
  stage_b_summary$subspecies_79 <- compute_cutoff_concordance(
    joined_table$ggdc_dddh_f2,
    joined_table$dddh_f2_pct,
    79.0
  )
  if ("dddh_f1_pct" %in% names(joined_table) && "ggdc_dddh_f1" %in% names(joined_table)) {
    stage_b_summary$f1_dddh <- compute_agreement_metrics(
      joined_table$ggdc_dddh_f1,
      joined_table$dddh_f1_pct,
      "dddh_f1_pct"
    )
  }
  if ("dddh_f3_pct" %in% names(joined_table) && "ggdc_dddh_f3" %in% names(joined_table)) {
    stage_b_summary$f3_dddh <- compute_agreement_metrics(
      joined_table$ggdc_dddh_f3,
      joined_table$dddh_f3_pct,
      "dddh_f3_pct"
    )
  }
  if (all(c("dddh_f2_ci_low", "dddh_f2_ci_high") %in% names(joined_table))) {
    ci_valid_mask <- is.finite(joined_table$ggdc_dddh_f2) &
      is.finite(joined_table$dddh_f2_ci_low) &
      is.finite(joined_table$dddh_f2_ci_high)
    if (sum(ci_valid_mask) > 0L) {
      stage_b_summary$local_ci_covers_ggdc_point_rate <- mean(
        joined_table$ggdc_dddh_f2[ci_valid_mask] >= joined_table$dddh_f2_ci_low[ci_valid_mask] &
          joined_table$ggdc_dddh_f2[ci_valid_mask] <= joined_table$dddh_f2_ci_high[ci_valid_mask]
      )
    }
  }
  optional_b_specs <- list(
    list(key = "f1_ci_low", local = "dddh_f1_ci_low", bench = "ggdc_ci_low_f1"),
    list(key = "f1_ci_high", local = "dddh_f1_ci_high", bench = "ggdc_ci_high_f1"),
    list(key = "f2_ci_low", local = "dddh_f2_ci_low", bench = "ggdc_ci_low_f2"),
    list(key = "f2_ci_high", local = "dddh_f2_ci_high", bench = "ggdc_ci_high_f2"),
    list(key = "f3_ci_low", local = "dddh_f3_ci_low", bench = "ggdc_ci_low_f3"),
    list(key = "f3_ci_high", local = "dddh_f3_ci_high", bench = "ggdc_ci_high_f3"),
    list(key = "prob70_f1", local = "prob_dddh_ge_70_f1", bench = "ggdc_prob70_f1"),
    list(key = "prob70_f2", local = "prob_dddh_ge_70_f2", bench = "ggdc_prob70_f2"),
    list(key = "prob70_f3", local = "prob_dddh_ge_70_f3", bench = "ggdc_prob70_f3")
  )
  for (spec_item in optional_b_specs) {
    if (spec_item$local %in% names(joined_table) &&
        spec_item$bench %in% names(joined_table) &&
        sum(is.finite(joined_table[[spec_item$local]]) & is.finite(joined_table[[spec_item$bench]])) >= 2L) {
      stage_b_summary[[spec_item$key]] <- compute_agreement_metrics(
        joined_table[[spec_item$bench]],
        joined_table[[spec_item$local]],
        spec_item$key
      )
    }
  }
}

# Stage C: Optional 2D (ANI, AF) skani prefilter recall sweep (0 FN for GGDC dDDH > 50%)
stage_c_summary <- list(available = FALSE)
merged_skani_table <- NULL
if (!is.null(cli_options$`skani-tsv`) &&
    file.exists(cli_options$`skani-tsv`) &&
    "ggdc_dddh_f2" %in% names(joined_table)) {
  skani_table <- fread(cli_options$`skani-tsv`)
  skani_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
  skani_selected_columns <- intersect(
    c(".pair_key", "skani_ani", "skani_af_query", "skani_af_ref"),
    names(skani_table)
  )
  cleaned_joined <- copy(joined_table)
  drop_columns <- intersect(c("skani_ani", "skani_af_query", "skani_af_ref"), names(cleaned_joined))
  if (length(drop_columns) > 0L) {
    cleaned_joined[, (drop_columns) := NULL]
  }
  merged_skani_table <- merge(
    cleaned_joined,
    skani_table[, ..skani_select_cols],
    by = ".pair_key"
  )
} else if ("skani_ani" %in% names(joined_table) && "ggdc_dddh_f2" %in% names(joined_table)) {
  merged_skani_table <- joined_table
}

if (!is.null(merged_skani_table) && nrow(merged_skani_table) > 0L) {
  stage_c_summary$available <- TRUE
  candidate_ani_cutoffs <- c(75, 78, 80, 82, 85)
  has_af_columns <- all(c("skani_af_query", "skani_af_ref") %in% names(merged_skani_table)) &&
    any(is.finite(merged_skani_table$skani_af_query) & is.finite(merged_skani_table$skani_af_ref))
  candidate_af_cutoffs <- if (has_af_columns) c(0, 5, 10, 15, 20) else c(0)
  observed_min_aligned_fraction <- if (has_af_columns) {
    pmin(as.numeric(merged_skani_table$skani_af_query), as.numeric(merged_skani_table$skani_af_ref))
  } else {
    rep(NA_real_, nrow(merged_skani_table))
  }

  positive_gt50_mask <- is.finite(merged_skani_table$ggdc_dddh_f2) &
    merged_skani_table$ggdc_dddh_f2 > 50.0
  low_coverage_artifact_mask <- rep(FALSE, nrow(merged_skani_table))
  if ("qc_flags" %in% names(merged_skani_table)) {
    low_coverage_artifact_mask <- low_coverage_artifact_mask | grepl("LOW_COVERAGE_D4_UNRELIABLE", merged_skani_table$qc_flags, fixed = TRUE)
  }
  if ("mean_cov" %in% names(merged_skani_table)) {
    low_coverage_artifact_mask <- low_coverage_artifact_mask | (is.finite(merged_skani_table$mean_cov) & merged_skani_table$mean_cov < 0.05)
  }
  reliable_gt50_mask <- positive_gt50_mask & !low_coverage_artifact_mask
  positive_gt50_count <- sum(positive_gt50_mask)
  reliable_gt50_count <- sum(reliable_gt50_mask)
  total_evaluated_count <- nrow(merged_skani_table)

  grid_entries <- list()
  for (ani_cutoff in candidate_ani_cutoffs) {
    for (af_cutoff in candidate_af_cutoffs) {
      retained_mask <- is.finite(merged_skani_table$skani_ani) &
        merged_skani_table$skani_ani >= ani_cutoff
      if (af_cutoff > 0) {
        retained_mask <- retained_mask & is.finite(observed_min_aligned_fraction) & observed_min_aligned_fraction >= af_cutoff
      }
      false_negative_count <- sum(positive_gt50_mask & !retained_mask)
      reliable_false_negative_count <- sum(reliable_gt50_mask & !retained_mask)
      recall_gt50 <- if (positive_gt50_count > 0L) {
        (positive_gt50_count - false_negative_count) / positive_gt50_count
      } else {
        NA_real_
      }
      recall_gt50_reliable <- if (reliable_gt50_count > 0L) {
        (reliable_gt50_count - reliable_false_negative_count) / reliable_gt50_count
      } else {
        NA_real_
      }
      grid_entries[[length(grid_entries) + 1L]] <- list(
        skani_ani_cutoff = ani_cutoff,
        skani_af_cutoff = af_cutoff,
        n_total = total_evaluated_count,
        n_ggdc_gt50 = positive_gt50_count,
        false_negatives_gt50 = false_negative_count,
        recall_gt50 = recall_gt50,
        n_ggdc_gt50_reliable = reliable_gt50_count,
        false_negatives_gt50_reliable = reliable_false_negative_count,
        recall_gt50_reliable = recall_gt50_reliable,
        pct_pairs_skipped = 100.0 * mean(!retained_mask),
        fraction_filtered_out = mean(!retained_mask)
      )
    }
  }
  stage_c_summary$af_available <- has_af_columns
  stage_c_summary$n_low_cov_artifacts_gt50 <- sum(positive_gt50_mask & low_coverage_artifact_mask)
  stage_c_summary$grid_2d <- grid_entries
  stage_c_summary$cutoff_sweep <- Filter(function(grid_row) grid_row$skani_af_cutoff == 0, grid_entries)
}

dec007_gates <- list(
  d4_pearson_r_ge_0_999 = !is.null(stage_a_summary$d4) && isTRUE(stage_a_summary$d4$pearson_r >= 0.999),
  d4_mae_le_0_002 = !is.null(stage_a_summary$d4) && isTRUE(stage_a_summary$d4$mae <= 0.002),
  f2_dddh_mae_le_1_0pct = isTRUE(stage_b_summary$available) &&
    !is.null(stage_b_summary$f2_dddh) &&
    isTRUE(stage_b_summary$f2_dddh$mae <= 1.0),
  f2_loa_within_pm_2_5pct = isTRUE(stage_b_summary$available) &&
    !is.null(stage_b_summary$f2_dddh) &&
    is.finite(stage_b_summary$f2_dddh$bland_altman_loa_low) &&
    is.finite(stage_b_summary$f2_dddh$bland_altman_loa_high) &&
    abs(stage_b_summary$f2_dddh$bland_altman_loa_low) <= 2.5 &&
    abs(stage_b_summary$f2_dddh$bland_altman_loa_high) <= 2.5,
  species_70_nongrey_concordance_ge_98pct = isTRUE(stage_b_summary$available) &&
    !is.null(stage_b_summary$species_70$non_grey_concordance) &&
    isTRUE(stage_b_summary$species_70$non_grey_concordance >= 0.98),
  subspecies_79_concordance_ge_98pct = isTRUE(stage_b_summary$available) &&
    !is.null(stage_b_summary$subspecies_79) &&
    isTRUE(stage_b_summary$subspecies_79$concordance >= 0.98)
)
dec007_gates$all_passed <- all(unlist(dec007_gates))

validation_summary <- list(
  n_pairs_matched = nrow(joined_table),
  dec007_gates = dec007_gates,
  stage_a_distance_agreement = stage_a_summary,
  stage_b_prediction_agreement = stage_b_summary,
  stage_c_skani_prefilter = stage_c_summary
)

write_json(
  validation_summary,
  file.path(cli_options$`out-dir`, "validation_summary.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)

# Diagnostic plots if ggdc_d4 is finite
if (!is.null(stage_a_summary$d4) && stage_a_summary$d4$n >= 2L) {
  plot_table <- joined_table[is.finite(ggdc_d4) & is.finite(d4)]
  scatter_plot <- ggplot(plot_table, aes(x = ggdc_d4, y = d4)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40") +
    geom_point(alpha = 0.85, size = 2.2, color = "#1f5a8a") +
    labs(
      title = "Stage A: GBDP Formula 2 (d4) Distance Agreement",
      subtitle = sprintf(
        "r = %.5f | MAE = %.5f | RMSE = %.5f (n = %d)",
        stage_a_summary$d4$pearson_r,
        stage_a_summary$d4$mae,
        stage_a_summary$d4$rmse,
        stage_a_summary$d4$n
      ),
      x = "GGDC 3.0 d4",
      y = "Local dddh-core d4"
    ) +
    theme_bw(base_size = 11)
  ggsave(
    file.path(cli_options$`out-dir`, "distance_agreement_d4.pdf"),
    scatter_plot,
    width = 6.2,
    height = 5.0
  )

  plot_table[, ba_mean := 0.5 * (ggdc_d4 + d4)]
  plot_table[, ba_diff := d4 - ggdc_d4]
  bland_altman_plot <- ggplot(plot_table, aes(x = ba_mean, y = ba_diff)) +
    geom_hline(yintercept = 0, color = "grey60") +
    geom_hline(
      yintercept = stage_a_summary$d4$bland_altman_bias,
      color = "#1f5a8a",
      linetype = "solid"
    ) +
    geom_hline(
      yintercept = stage_a_summary$d4$bland_altman_loa_low,
      color = "#b22222",
      linetype = "dashed"
    ) +
    geom_hline(
      yintercept = stage_a_summary$d4$bland_altman_loa_high,
      color = "#b22222",
      linetype = "dashed"
    ) +
    geom_point(alpha = 0.85, size = 2.2) +
    labs(
      title = "Bland-Altman: Local d4 minus GGDC 3.0 d4",
      subtitle = sprintf(
        "Bias = %.5f | 95%% LoA = [%.5f, %.5f]",
        stage_a_summary$d4$bland_altman_bias,
        stage_a_summary$d4$bland_altman_loa_low,
        stage_a_summary$d4$bland_altman_loa_high
      ),
      x = "Mean d4",
      y = "Local d4 - GGDC d4"
    ) +
    theme_bw(base_size = 11)
  ggsave(
    file.path(cli_options$`out-dir`, "bland_altman_d4.pdf"),
    bland_altman_plot,
    width = 6.2,
    height = 4.8
  )
}

report_lines <- c(
  "# Benchmark Validation Report (`dDDH_tool`)",
  "",
  sprintf("- Matched pairs: **%d**", nrow(joined_table)),
  "",
  "## Stage A — Raw GBDP Distance Agreement (`d0`, `d4`, `d6`, `delta_gc`)",
  "",
  "| Metric | n | Pearson r | Spearman rho | MAE | RMSE | Bland-Altman Bias | 95% LoA |",
  "| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |"
)

for (metric_entry in stage_a_summary) {
  if (!is.null(metric_entry) && !is.null(metric_entry$pearson_r)) {
    report_lines <- c(report_lines, sprintf(
      "| `%s` | %d | %.6f | %.6f | %.6f | %.6f | %.6f | [%.6f, %.6f] |",
      metric_entry$metric,
      metric_entry$n,
      metric_entry$pearson_r,
      metric_entry$spearman_rho,
      metric_entry$mae,
      metric_entry$rmse,
      metric_entry$bland_altman_bias,
      metric_entry$bland_altman_loa_low,
      metric_entry$bland_altman_loa_high
    ))
  }
}

report_lines <- c(report_lines, "", "## Stage B — Calibrated dDDH% Prediction Agreement", "")
if (stage_b_summary$available) {
  report_lines <- c(
    report_lines,
    sprintf(
      "- Formula 2 dDDH%% MAE: **%.3f%%**, RMSE: **%.3f%%**, Pearson r: **%.5f**",
      stage_b_summary$f2_dddh$mae,
      stage_b_summary$f2_dddh$rmse,
      stage_b_summary$f2_dddh$pearson_r
    ),
    sprintf(
      "- 70%% Species Boundary Concordance: **%.2f%%** (kappa = %.4f, non-grey [65-75%%] = %s)",
      100 * stage_b_summary$species_70$concordance,
      stage_b_summary$species_70$cohens_kappa,
      if (!is.null(stage_b_summary$species_70$non_grey_concordance)) {
        sprintf("%.2f%%", 100 * stage_b_summary$species_70$non_grey_concordance)
      } else "N/A"
    ),
    sprintf(
      "- 79%% Subspecies Boundary Concordance: **%.2f%%** (kappa = %.4f)",
      100 * stage_b_summary$subspecies_79$concordance,
      stage_b_summary$subspecies_79$cohens_kappa
    )
  )
  if (!is.null(stage_b_summary$f2_ci_low) && !is.null(stage_b_summary$f2_ci_high)) {
    report_lines <- c(
      report_lines,
      sprintf(
        "- Formula 2 Model C.I. MAE: `ci_low` = **%.3f%%** (max **%.3f%%**), `ci_high` = **%.3f%%** (max **%.3f%%**)",
        stage_b_summary$f2_ci_low$mae,
        stage_b_summary$f2_ci_low$max_abs_err,
        stage_b_summary$f2_ci_high$mae,
        stage_b_summary$f2_ci_high$max_abs_err
      )
    )
  }
  if (!is.null(stage_b_summary$prob70_f2)) {
    report_lines <- c(
      report_lines,
      sprintf(
        "- `Prob(DDH >= 70%%)` Formula 2 MAE: **%.3f%%** (max **%.3f%%**)",
        stage_b_summary$prob70_f2$mae,
        stage_b_summary$prob70_f2$max_abs_err
      )
    )
  }
} else {
  report_lines <- c(
    report_lines,
    "- *Not evaluated (no calibrated predictions supplied; Stage A evaluated independently).*"
  )
}

if (stage_c_summary$available && length(stage_c_summary$grid_2d) > 0L) {
  report_lines <- c(
    report_lines,
    "",
    "## Stage C — `skani` 2D `(ANI, AF)` Prefilter Recall Sweep (`GGDC dDDH > 50%`)",
    "",
    "| ANI Cutoff | Min AF Cutoff | Total Pairs | All Pairs dDDH > 50% | All FN | All Recall | Reliable Pairs (>50%) | Reliable FN | Reliable Recall | Pairs Skipped (%) |",
    "| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
  )
  for (grid_row in stage_c_summary$grid_2d) {
    report_lines <- c(report_lines, sprintf(
      "| %.1f%% | %.1f%% | %d | %d | %d | %s | %d | %d | %s | %.2f%% |",
      grid_row$skani_ani_cutoff,
      grid_row$skani_af_cutoff,
      grid_row$n_total,
      grid_row$n_ggdc_gt50,
      grid_row$false_negatives_gt50,
      if (is.finite(grid_row$recall_gt50)) sprintf("%.2f%%", 100.0 * grid_row$recall_gt50) else "NA",
      grid_row$n_ggdc_gt50_reliable,
      grid_row$false_negatives_gt50_reliable,
      if (is.finite(grid_row$recall_gt50_reliable)) sprintf("%.2f%%", 100.0 * grid_row$recall_gt50_reliable) else "NA",
      grid_row$pct_pairs_skipped
    ))
  }
}

report_lines <- c(
  report_lines,
  "",
  "## DEC-007 Acceptance Gates",
  "",
  sprintf("- `all_passed`: **%s**", ifelse(isTRUE(dec007_gates$all_passed), "TRUE", "FALSE")),
  sprintf("- `d4_pearson_r >= 0.999`: **%s**", ifelse(isTRUE(dec007_gates$d4_pearson_r_ge_0_999), "PASS", "FAIL")),
  sprintf("- `d4_mae <= 0.002`: **%s**", ifelse(isTRUE(dec007_gates$d4_mae_le_0_002), "PASS", "FAIL")),
  sprintf("- `f2_dddh_mae <= 1.0%%`: **%s**", ifelse(isTRUE(dec007_gates$f2_dddh_mae_le_1_0pct), "PASS", "FAIL")),
  sprintf("- `f2_loa within +/- 2.5%%`: **%s**", ifelse(isTRUE(dec007_gates$f2_loa_within_pm_2_5pct), "PASS", "FAIL")),
  sprintf("- `species_70 non-grey [65-75%%] >= 98%%`: **%s**", ifelse(isTRUE(dec007_gates$species_70_nongrey_concordance_ge_98pct), "PASS", "FAIL")),
  sprintf("- `subspecies_79 >= 98%%`: **%s**", ifelse(isTRUE(dec007_gates$subspecies_79_concordance_ge_98pct), "PASS", "FAIL"))
)

writeLines(report_lines, file.path(cli_options$`out-dir`, "validation_report.md"))
cat(sprintf(
  "[validate_benchmark.R] Wrote validation artifacts to %s (n=%d pairs)\n",
  cli_options$`out-dir`,
  nrow(joined_table)
))
