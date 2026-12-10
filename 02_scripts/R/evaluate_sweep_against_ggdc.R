#!/usr/bin/env Rscript
# evaluate_sweep_against_ggdc.R — Score every parameter profile in --profiles-dir against
# ingested GGDC 3.0 reference values (Stage A overall & S2, Stage B CV dDDH% & boundary
# concordance, and wall/BLAST speedup) to rank profiles and plot the d4 Pareto frontier.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

option_list <- list(
  make_option("--ggdc-filled-tsv", type = "character", default = NULL,
              help = "Filled benchmark TSV containing ggdc_d0/d4/d6, ggdc_dddh_f2, and genome labels"),
  make_option("--profiles-dir", type = "character", default = NULL,
              help = "Directory of <profile_name>.tsv (and optional .manifest.json) outputs"),
  make_option("--out-dir", type = "character", default = "04_results/ggdc_profile_evaluation",
              help = "Output directory for profile_leaderboard.tsv, profile_pareto_d4.pdf, and JSON summary [default: %default]"),
  make_option("--cv-mode", type = "character", default = "loo",
              help = "Cross-validation mode for Stage B Formula 2 GLM: loo | kfold [default: %default]"),
  make_option("--transform", type = "character", default = "log",
              help = "Distance predictor transform for Stage B GLM: log | linear [default: %default]"),
  make_option("--log-eps", type = "double", default = 1e-6,
              help = "Distance floor before log(d4) [default: %default]"),
  make_option("--baseline-profile", type = "character", default = "baseline",
              help = "Baseline profile name used for speedup ratios [default: %default]"),
  make_option("--seed", type = "integer", default = 20261204L,
              help = "Deterministic RNG seed for k-fold cross-validation [default: %default]")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (is.null(cli_options$`ggdc-filled-tsv`) || !file.exists(cli_options$`ggdc-filled-tsv`)) {
  stop("--ggdc-filled-tsv must point to an existing benchmark TSV file.")
}
if (is.null(cli_options$`profiles-dir`) || !dir.exists(cli_options$`profiles-dir`)) {
  stop("--profiles-dir must point to an existing directory of profile TSV files.")
}
if (!cli_options$`cv-mode` %in% c("loo", "kfold")) {
  stop("--cv-mode must be 'loo' or 'kfold'.")
}
if (!cli_options$transform %in% c("log", "linear")) {
  stop("--transform must be 'log' or 'linear'.")
}
set.seed(cli_options$seed)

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

compute_distance_metrics <- function(observed_values, predicted_values) {
  valid_mask <- is.finite(observed_values) & is.finite(predicted_values)
  valid_count <- sum(valid_mask)
  if (valid_count == 0L) {
    return(list(
      n = 0L,
      pearson_r = NA_real_,
      mae = NA_real_,
      rmse = NA_real_,
      bias = NA_real_,
      max_abs_err = NA_real_
    ))
  }
  observed_clean <- observed_values[valid_mask]
  predicted_clean <- predicted_values[valid_mask]
  residuals <- predicted_clean - observed_clean
  pearson_value <- if (valid_count >= 2L && stats::sd(observed_clean) > 0 && stats::sd(predicted_clean) > 0) {
    suppressWarnings(stats::cor(observed_clean, predicted_clean, method = "pearson"))
  } else {
    NA_real_
  }
  list(
    n = valid_count,
    pearson_r = pearson_value,
    mae = mean(abs(residuals)),
    rmse = sqrt(mean(residuals^2)),
    bias = mean(residuals),
    max_abs_err = max(abs(residuals))
  )
}

evaluate_cross_validated_formula_two <- function(
  distance_vector,
  target_dddh_pct,
  cross_val_mode,
  transform_mode = "log",
  log_epsilon = 1e-6
) {
  valid_mask <- is.finite(distance_vector) & is.finite(target_dddh_pct)
  valid_count <- sum(valid_mask)
  if (valid_count < 5L || length(unique(distance_vector[valid_mask])) < 2L) {
    return(list(
      cv_n = valid_count,
      cv_f2_dddh_mae = NA_real_,
      cv_f2_dddh_rmse = NA_real_,
      cv_species_70_concordance = NA_real_,
      cv_species_70_nongrey_n = 0L,
      cv_species_70_nongrey_concordance = NA_real_,
      cv_subspecies_79_concordance = NA_real_,
      cv_subspecies_79_nongrey_concordance = NA_real_
    ))
  }

  raw_distances <- as.numeric(distance_vector[valid_mask])
  response_pct <- as.numeric(target_dddh_pct[valid_mask])
  response_prop <- pmin(pmax(response_pct / 100.0, 1e-6), 1.0 - 1e-6)

  encode_predictor <- function(dist_vec) {
    if (transform_mode == "log") {
      log(pmax(dist_vec, log_epsilon))
    } else {
      dist_vec
    }
  }

  fold_assignments <- if (cross_val_mode == "loo") {
    seq_len(valid_count)
  } else {
    fold_count <- min(5L, valid_count)
    ordered_indices <- order(response_pct, raw_distances)
    assigned <- integer(valid_count)
    assigned[ordered_indices] <- rep(seq_len(fold_count), length.out = valid_count)
    assigned
  }

  oof_predictions <- rep(NA_real_, valid_count)
  unique_folds <- sort(unique(fold_assignments))
  for (held_out_fold in unique_folds) {
    train_mask <- fold_assignments != held_out_fold
    test_mask <- fold_assignments == held_out_fold
    if (transform_mode == "log") {
      interior_train <- train_mask & (raw_distances > 0.0) & (raw_distances < 1.0)
      if (sum(interior_train) >= 3L && length(unique(raw_distances[interior_train])) >= 2L) {
        train_mask <- interior_train
      }
    }
    if (sum(train_mask) < 3L || length(unique(raw_distances[train_mask])) < 2L) {
      next
    }
    train_frame <- data.frame(
      predictor_distance = encode_predictor(raw_distances[train_mask]),
      response_proportion = response_prop[train_mask]
    )
    fitted_glm <- tryCatch(
      suppressWarnings(
        stats::glm(
          response_proportion ~ predictor_distance,
          family = stats::quasibinomial(link = "logit"),
          data = train_frame
        )
      ),
      error = function(fit_error) NULL
    )
    if (!is.null(fitted_glm)) {
      test_distances <- raw_distances[test_mask]
      fold_preds <- rep(NA_real_, length(test_distances))
      zero_indices <- test_distances <= 0.0
      one_indices <- test_distances >= 1.0
      midpoint_index <- !zero_indices & !one_indices
      fold_preds[zero_indices] <- 100.0
      fold_preds[one_indices] <- 0.0
      if (any(midpoint_index)) {
        mid_frame <- data.frame(predictor_distance = encode_predictor(test_distances[midpoint_index]))
        fold_preds[midpoint_index] <- as.numeric(
          stats::predict(fitted_glm, newdata = mid_frame, type = "response")
        ) * 100.0
      }
      oof_predictions[test_mask] <- fold_preds
    }
  }

  prediction_valid_mask <- is.finite(oof_predictions)
  if (sum(prediction_valid_mask) < 2L) {
    return(list(
      cv_n = sum(prediction_valid_mask),
      cv_f2_dddh_mae = NA_real_,
      cv_f2_dddh_rmse = NA_real_,
      cv_species_70_concordance = NA_real_,
      cv_species_70_nongrey_n = 0L,
      cv_species_70_nongrey_concordance = NA_real_,
      cv_subspecies_79_concordance = NA_real_,
      cv_subspecies_79_nongrey_concordance = NA_real_
    ))
  }

  observed_eval <- response_pct[prediction_valid_mask]
  predicted_eval <- oof_predictions[prediction_valid_mask]
  errors <- predicted_eval - observed_eval
  non_grey_mask <- (observed_eval < 65.0) | (observed_eval > 75.0)

  list(
    cv_n = length(observed_eval),
    cv_f2_dddh_mae = mean(abs(errors)),
    cv_f2_dddh_rmse = sqrt(mean(errors^2)),
    cv_species_70_concordance = mean((observed_eval >= 70.0) == (predicted_eval >= 70.0)),
    cv_species_70_nongrey_n = sum(non_grey_mask),
    cv_species_70_nongrey_concordance = if (sum(non_grey_mask) > 0L) {
      mean((observed_eval[non_grey_mask] >= 70.0) == (predicted_eval[non_grey_mask] >= 70.0))
    } else NA_real_,
    cv_subspecies_79_concordance = mean((observed_eval >= 79.0) == (predicted_eval >= 79.0)),
    cv_subspecies_79_nongrey_concordance = if (sum(non_grey_mask) > 0L) {
      mean((observed_eval[non_grey_mask] >= 79.0) == (predicted_eval[non_grey_mask] >= 79.0))
    } else NA_real_
  )
}

ggdc_table <- fread(cli_options$`ggdc-filled-tsv`)
query_column <- if ("query_fasta" %in% names(ggdc_table)) {
  "query_fasta"
} else if ("fasta_a" %in% names(ggdc_table)) {
  "fasta_a"
} else if ("query_label" %in% names(ggdc_table)) {
  "query_label"
} else {
  stop("--ggdc-filled-tsv missing query_fasta / fasta_a / query_label column.")
}
reference_column <- if ("ref_fasta" %in% names(ggdc_table)) {
  "ref_fasta"
} else if ("fasta_b" %in% names(ggdc_table)) {
  "fasta_b"
} else if ("ref_label" %in% names(ggdc_table)) {
  "ref_label"
} else {
  stop("--ggdc-filled-tsv missing ref_fasta / fasta_b / ref_label column.")
}

ggdc_table[, .pair_key := build_canonical_pair_key(get(query_column), get(reference_column))]
ggdc_table <- unique(ggdc_table, by = ".pair_key")

profile_tsv_files <- sort(list.files(
  cli_options$`profiles-dir`,
  pattern = "\\.tsv$",
  full.names = TRUE
))
if (length(profile_tsv_files) == 0L) {
  stop(sprintf("No *.tsv profile files found in %s", cli_options$`profiles-dir`))
}

leaderboard_rows <- vector("list", length(profile_tsv_files))
for (file_index in seq_along(profile_tsv_files)) {
  profile_tsv_path <- profile_tsv_files[file_index]
  profile_name <- sub("\\.tsv$", "", basename(profile_tsv_path))
  manifest_path <- file.path(cli_options$`profiles-dir`, paste0(profile_name, ".manifest.json"))

  profile_table <- fread(profile_tsv_path)
  if (!"status" %in% names(profile_table)) profile_table[, status := "OK"]
  profile_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
  profile_table <- unique(profile_table, by = ".pair_key")

  joined_table <- merge(
    ggdc_table,
    profile_table[, .(
      .pair_key,
      d0,
      d4,
      d6,
      status,
      elapsed_ms
    )],
    by = ".pair_key"
  )
  ok_joined <- joined_table[status == "OK"]

  d4_statistics <- compute_distance_metrics(ok_joined$ggdc_d4, ok_joined$d4)
  d0_statistics <- if ("ggdc_d0" %in% names(ok_joined)) {
    compute_distance_metrics(ok_joined$ggdc_d0, ok_joined$d0)
  } else {
    list(n = 0L, pearson_r = NA_real_, mae = NA_real_, rmse = NA_real_, bias = NA_real_, max_abs_err = NA_real_)
  }
  d6_statistics <- if ("ggdc_d6" %in% names(ok_joined)) {
    compute_distance_metrics(ok_joined$ggdc_d6, ok_joined$d6)
  } else {
    list(n = 0L, pearson_r = NA_real_, mae = NA_real_, rmse = NA_real_, bias = NA_real_, max_abs_err = NA_real_)
  }

  s2_subset <- if ("stratum" %in% names(ok_joined)) {
    ok_joined[grepl("^S2", stratum)]
  } else {
    ok_joined[0]
  }
  s2_d4_statistics <- compute_distance_metrics(s2_subset$ggdc_d4, s2_subset$d4)

  cross_validation_statistics <- if ("ggdc_dddh_f2" %in% names(ok_joined)) {
    evaluate_cross_validated_formula_two(
      ok_joined$d4,
      ok_joined$ggdc_dddh_f2,
      cli_options$`cv-mode`,
      cli_options$transform,
      cli_options$`log-eps`
    )
  } else {
    list(
      cv_n = 0L,
      cv_f2_dddh_mae = NA_real_,
      cv_f2_dddh_rmse = NA_real_,
      cv_species_70_concordance = NA_real_,
      cv_species_70_nongrey_n = 0L,
      cv_species_70_nongrey_concordance = NA_real_,
      cv_subspecies_79_concordance = NA_real_,
      cv_subspecies_79_nongrey_concordance = NA_real_
    )
  }

  wall_clock_ms <- NA_real_
  blastn_ms_sum <- NA_real_
  hsp_trim_ms_sum <- NA_real_
  word_size_setting <- "default"
  trim_mode_setting <- "unknown"
  if (file.exists(manifest_path)) {
    manifest_object <- fromJSON(manifest_path)
    wall_clock_ms <- as.numeric(manifest_object$summary$total_elapsed_ms)
    blastn_ms_sum <- as.numeric(manifest_object$timings_ms$blastn_stream_ms_sum)
    hsp_trim_ms_sum <- as.numeric(manifest_object$timings_ms$hsp_trim_ms_sum)
    if (!is.null(manifest_object$parameters$word_size)) {
      word_size_setting <- as.character(manifest_object$parameters$word_size)
    }
    if (!is.null(manifest_object$parameters$trim_mode)) {
      trim_mode_setting <- as.character(manifest_object$parameters$trim_mode)
    }
  } else if ("elapsed_ms" %in% names(profile_table)) {
    wall_clock_ms <- sum(as.numeric(profile_table$elapsed_ms), na.rm = TRUE)
  }

  runtime_metric_ms <- if (is.finite(blastn_ms_sum) && blastn_ms_sum > 0) {
    blastn_ms_sum
  } else {
    wall_clock_ms
  }

  leaderboard_rows[[file_index]] <- data.table(
    profile_name = profile_name,
    word_size = word_size_setting,
    trim_mode = trim_mode_setting,
    n_pairs_matched = d4_statistics$n,
    d4_pearson_r = d4_statistics$pearson_r,
    d4_mae = d4_statistics$mae,
    d4_rmse = d4_statistics$rmse,
    d4_bias = d4_statistics$bias,
    d4_max_abs_err = d4_statistics$max_abs_err,
    s2_n = s2_d4_statistics$n,
    s2_d4_pearson_r = s2_d4_statistics$pearson_r,
    s2_d4_mae = s2_d4_statistics$mae,
    s2_d4_rmse = s2_d4_statistics$rmse,
    s2_d4_bias = s2_d4_statistics$bias,
    d0_pearson_r = d0_statistics$pearson_r,
    d0_mae = d0_statistics$mae,
    d0_rmse = d0_statistics$rmse,
    d0_bias = d0_statistics$bias,
    d0_max_abs_err = d0_statistics$max_abs_err,
    d6_pearson_r = d6_statistics$pearson_r,
    d6_mae = d6_statistics$mae,
    d6_rmse = d6_statistics$rmse,
    d6_bias = d6_statistics$bias,
    d6_max_abs_err = d6_statistics$max_abs_err,
    cv_n = cross_validation_statistics$cv_n,
    cv_f2_dddh_mae = cross_validation_statistics$cv_f2_dddh_mae,
    cv_f2_dddh_rmse = cross_validation_statistics$cv_f2_dddh_rmse,
    cv_species_70_concordance = cross_validation_statistics$cv_species_70_concordance,
    cv_species_70_nongrey_n = cross_validation_statistics$cv_species_70_nongrey_n,
    cv_species_70_nongrey_concordance = cross_validation_statistics$cv_species_70_nongrey_concordance,
    cv_subspecies_79_concordance = cross_validation_statistics$cv_subspecies_79_concordance,
    cv_subspecies_79_nongrey_concordance = cross_validation_statistics$cv_subspecies_79_nongrey_concordance,
    wall_clock_ms = wall_clock_ms,
    blastn_ms_sum = blastn_ms_sum,
    hsp_trim_ms_sum = hsp_trim_ms_sum,
    runtime_metric_ms = runtime_metric_ms
  )
}

leaderboard_table <- rbindlist(leaderboard_rows, use.names = TRUE)

baseline_rows <- leaderboard_table[profile_name == cli_options$`baseline-profile`]
baseline_wall_ms <- if (nrow(baseline_rows) == 1L && is.finite(baseline_rows$wall_clock_ms[1L])) {
  baseline_rows$wall_clock_ms[1L]
} else {
  max(leaderboard_table$wall_clock_ms, na.rm = TRUE)
}
baseline_blast_ms <- if (nrow(baseline_rows) == 1L && is.finite(baseline_rows$blastn_ms_sum[1L]) && baseline_rows$blastn_ms_sum[1L] > 0) {
  baseline_rows$blastn_ms_sum[1L]
} else {
  max(leaderboard_table$runtime_metric_ms, na.rm = TRUE)
}

leaderboard_table[, `:=`(
  wall_speedup_vs_baseline = ifelse(
    is.finite(wall_clock_ms) & wall_clock_ms > 0 & is.finite(baseline_wall_ms),
    baseline_wall_ms / wall_clock_ms,
    NA_real_
  ),
  blastn_speedup_vs_baseline = ifelse(
    is.finite(runtime_metric_ms) & runtime_metric_ms > 0 & is.finite(baseline_blast_ms),
    baseline_blast_ms / runtime_metric_ms,
    NA_real_
  )
)]

# Compute Pareto-optimality over (runtime_metric_ms MIN, d4_mae MIN)
profile_count <- nrow(leaderboard_table)
pareto_flags <- rep(FALSE, profile_count)
for (candidate_index in seq_len(profile_count)) {
  candidate_mae <- leaderboard_table$d4_mae[candidate_index]
  candidate_runtime <- leaderboard_table$runtime_metric_ms[candidate_index]
  if (!is.finite(candidate_mae) || !is.finite(candidate_runtime)) {
    next
  }
  dominated <- FALSE
  for (other_index in seq_len(profile_count)) {
    if (other_index == candidate_index) next
    other_mae <- leaderboard_table$d4_mae[other_index]
    other_runtime <- leaderboard_table$runtime_metric_ms[other_index]
    if (!is.finite(other_mae) || !is.finite(other_runtime)) next
    if (other_mae <= candidate_mae && other_runtime <= candidate_runtime &&
        (other_mae < candidate_mae || other_runtime < candidate_runtime)) {
      dominated <- TRUE
      break
    }
  }
  pareto_flags[candidate_index] <- !dominated
}
leaderboard_table[, is_pareto_optimal_d4 := pareto_flags]

setorderv(
  leaderboard_table,
  cols = c("d4_mae", "s2_d4_mae", "runtime_metric_ms"),
  order = c(1L, 1L, 1L),
  na.last = TRUE
)

dir.create(cli_options$`out-dir`, recursive = TRUE, showWarnings = FALSE)
leaderboard_tsv_path <- file.path(cli_options$`out-dir`, "profile_leaderboard.tsv")
summary_json_path <- file.path(cli_options$`out-dir`, "profile_evaluation_summary.json")
pareto_pdf_path <- file.path(cli_options$`out-dir`, "profile_pareto_d4.pdf")

fwrite(leaderboard_table, leaderboard_tsv_path, sep = "\t", na = "NA", quote = FALSE)

summary_payload <- list(
  ggdc_filled_tsv = cli_options$`ggdc-filled-tsv`,
  profiles_dir = cli_options$`profiles-dir`,
  cv_mode = cli_options$`cv-mode`,
  baseline_profile = cli_options$`baseline-profile`,
  n_profiles_scored = nrow(leaderboard_table),
  top_ranked_profile = if (nrow(leaderboard_table) > 0L) leaderboard_table$profile_name[1L] else NULL,
  pareto_optimal_profiles = as.list(leaderboard_table[is_pareto_optimal_d4 == TRUE]$profile_name),
  leaderboard = leaderboard_table
)
write_json(summary_payload, summary_json_path, auto_unbox = TRUE, pretty = TRUE)

plot_data <- leaderboard_table[is.finite(d4_mae) & is.finite(blastn_speedup_vs_baseline)]
if (nrow(plot_data) > 0L) {
  pareto_curve <- plot_data[is_pareto_optimal_d4 == TRUE][order(blastn_speedup_vs_baseline)]
  pareto_plot <- ggplot(plot_data, aes(x = blastn_speedup_vs_baseline, y = d4_mae)) +
    geom_hline(yintercept = 0.002, linetype = "dashed", color = "#b22222", linewidth = 0.5)
  if (nrow(pareto_curve) >= 2L) {
    pareto_plot <- pareto_plot +
      geom_line(data = pareto_curve, color = "#1f5a8a", linewidth = 0.8, alpha = 0.75)
  }
  pareto_plot <- pareto_plot +
    geom_point(aes(color = is_pareto_optimal_d4, shape = is_pareto_optimal_d4), size = 3.2) +
    geom_text(
      aes(label = profile_name),
      vjust = -0.8,
      hjust = 0.5,
      size = 3.0,
      check_overlap = FALSE
    ) +
    scale_color_manual(
      values = c("FALSE" = "#6c757d", "TRUE" = "#1f5a8a"),
      labels = c("FALSE" = "Dominated", "TRUE" = "Pareto-optimal"),
      name = "Frontier"
    ) +
    scale_shape_manual(
      values = c("FALSE" = 16, "TRUE" = 17),
      labels = c("FALSE" = "Dominated", "TRUE" = "Pareto-optimal"),
      name = "Frontier"
    ) +
    expand_limits(y = 0) +
    labs(
      title = "Parameter Profile Pareto Curve: Speedup vs. GGDC 3.0 d4 MAE",
      subtitle = "Dashed red line = Stage A d4 MAE acceptance threshold (0.002)",
      x = "BLAST Speedup vs. Baseline (x)",
      y = "d4 MAE vs. GGDC 3.0"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom")
  ggsave(pareto_pdf_path, pareto_plot, width = 7.0, height = 5.2)
}

cat(sprintf(
  "[evaluate_sweep_against_ggdc.R] Scored %d profile(s) -> %s\n",
  nrow(leaderboard_table),
  leaderboard_tsv_path
))
print(leaderboard_table[, .(
  profile_name,
  n_pairs_matched,
  d4_mae,
  s2_d4_mae,
  cv_f2_dddh_mae,
  blastn_speedup_vs_baseline,
  is_pareto_optimal_d4
)])
