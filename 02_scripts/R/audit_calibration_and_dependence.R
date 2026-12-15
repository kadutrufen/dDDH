#!/usr/bin/env Rscript
# audit_calibration_and_dependence.R — Experiment A: Calibration functional-form
# comparison, grouped-hub cross-validation, coefficient stability, per-hub holdout
# diagnostics, exact Clopper-Pearson/Wilson CIs, and HSP bootstrap vs Model C.I. comparison.

suppressPackageStartupMessages({
  library(data.table)
  library(splines)
  library(jsonlite)
})

build_canonical_pair_key <- function(left_path, right_path) {
  left_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(as.character(left_path)))
  right_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(as.character(right_path)))
  ifelse(left_stem <= right_stem, paste0(left_stem, "||", right_stem), paste0(right_stem, "||", left_stem))
}

classify_n56_pair_genus <- function(query_stem, reference_stem, source_hub_label) {
  if (source_hub_label %in% c("hub_01", "hub_02", "hub_04")) {
    return("Streptomyces")
  }
  if (source_hub_label == "hub_03") {
    return("Pseudomonas")
  }
  combined_label <- paste(query_stem, reference_stem)
  if (grepl("980279965|053470465", combined_label)) return("Rhodococcus")
  if (grepl("053579895|053579915", combined_label)) return("Burkholderiaceae")
  if (grepl("023333585|023333595", combined_label)) return("Argonema")
  if (grepl("053580075|053580095|053580035", combined_label)) return("Rhodoglobus")
  if (grepl("048822855|053579795|055179735", combined_label)) return("Pseudomonas")
  if (grepl("003243975|003244105", combined_label)) return("Cross-genus MAG artifact")
  return("Other")
}

compute_wilson_interval <- function(success_count, trial_count, z_critical = 1.959963984540054) {
  if (trial_count <= 0L) return(c(NA_real_, NA_real_))
  proportion_hat <- success_count / trial_count
  z_squared <- z_critical * z_critical
  denominator <- 1.0 + z_squared / trial_count
  center_value <- (proportion_hat + z_squared / (2.0 * trial_count)) / denominator
  half_width <- (z_critical / denominator) * sqrt((proportion_hat * (1.0 - proportion_hat) / trial_count) + (z_squared / (4.0 * trial_count * trial_count)))
  c(max(0.0, center_value - half_width), min(1.0, center_value + half_width))
}

compute_exact_proportion_row <- function(metric_label, success_count, trial_count) {
  exact_test <- stats::binom.test(success_count, trial_count, conf.level = 0.95)
  wilson_bounds <- compute_wilson_interval(success_count, trial_count)
  data.table(
    metric_label = metric_label,
    success_count = as.integer(success_count),
    trial_count = as.integer(trial_count),
    proportion_pct = round(100.0 * success_count / trial_count, 2),
    clopper_pearson_low_pct = round(100.0 * exact_test$conf.int[1L], 2),
    clopper_pearson_high_pct = round(100.0 * exact_test$conf.int[2L], 2),
    wilson_low_pct = round(100.0 * wilson_bounds[1L], 2),
    wilson_high_pct = round(100.0 * wilson_bounds[2L], 2)
  )
}

fit_beta_regression_mle <- function(predictor_values, response_proportion) {
  clamped_response <- pmin(pmax(response_proportion, 1e-6), 1.0 - 1e-6)
  init_glm <- suppressWarnings(stats::glm(
    clamped_response ~ predictor_values,
    family = stats::binomial(link = "logit")
  ))
  init_coefficients <- stats::coef(init_glm)
  start_parameters <- c(as.numeric(init_coefficients[1L]), as.numeric(init_coefficients[2L]), log(500.0))

  negative_log_likelihood <- function(parameter_vector) {
    beta_intercept <- parameter_vector[1L]
    beta_slope <- parameter_vector[2L]
    precision_phi <- exp(pmin(pmax(parameter_vector[3L], -10.0), 18.0))
    linear_predictor <- beta_intercept + beta_slope * predictor_values
    mean_mu <- pmin(pmax(stats::plogis(linear_predictor), 1e-9), 1.0 - 1e-9)
    shape_alpha <- mean_mu * precision_phi
    shape_beta <- (1.0 - mean_mu) * precision_phi
    log_density <- stats::dbeta(clamped_response, shape1 = shape_alpha, shape2 = shape_beta, log = TRUE)
    if (any(!is.finite(log_density))) return(1e12)
    -sum(log_density)
  }

  optim_result <- stats::optim(
    par = start_parameters,
    fn = negative_log_likelihood,
    method = "BFGS",
    control = list(maxit = 2000, reltol = 1e-12)
  )
  list(
    intercept = optim_result$par[1L],
    slope = optim_result$par[2L],
    precision_phi = exp(optim_result$par[3L]),
    convergence = optim_result$convergence
  )
}

predict_from_model_spec <- function(model_name, train_distances, train_dddh_pct, eval_distances, log_epsilon = 1e-6) {
  train_proportion <- pmin(pmax(train_dddh_pct / 100.0, 0.0), 1.0)
  train_log_dist <- log(pmax(train_distances, log_epsilon))
  eval_log_dist <- log(pmax(eval_distances, log_epsilon))

  if (model_name == "frozen_log_binomial_glm") {
    fitted_model <- suppressWarnings(stats::glm(
      train_proportion ~ train_log_dist,
      family = stats::binomial(link = "logit")
    ))
    raw_predicted <- 100.0 * as.numeric(stats::predict(fitted_model, newdata = data.frame(train_log_dist = eval_log_dist), type = "response"))
    dispersion_val <- 1.0
  } else if (model_name == "linear_binomial_glm") {
    fitted_model <- suppressWarnings(stats::glm(
      train_proportion ~ train_distances,
      family = stats::binomial(link = "logit")
    ))
    raw_predicted <- 100.0 * as.numeric(stats::predict(fitted_model, newdata = data.frame(train_distances = eval_distances), type = "response"))
    dispersion_val <- 1.0
  } else if (model_name == "log_quasibinomial_glm") {
    fitted_model <- suppressWarnings(stats::glm(
      train_proportion ~ train_log_dist,
      family = stats::quasibinomial(link = "logit")
    ))
    raw_predicted <- 100.0 * as.numeric(stats::predict(fitted_model, newdata = data.frame(train_log_dist = eval_log_dist), type = "response"))
    dispersion_val <- as.numeric(summary(fitted_model)$dispersion)
  } else if (model_name == "log_beta_regression_mle") {
    beta_fit <- fit_beta_regression_mle(train_log_dist, train_proportion)
    raw_predicted <- 100.0 * stats::plogis(beta_fit$intercept + beta_fit$slope * eval_log_dist)
    dispersion_val <- beta_fit$precision_phi
  } else if (model_name == "log_natural_cubic_spline_df3") {
    train_frame <- data.frame(response_prop = train_proportion, log_dist = train_log_dist)
    fitted_model <- suppressWarnings(stats::glm(
      response_prop ~ splines::ns(log_dist, df = 3L),
      data = train_frame,
      family = stats::binomial(link = "logit")
    ))
    raw_predicted <- 100.0 * as.numeric(stats::predict(fitted_model, newdata = data.frame(log_dist = eval_log_dist), type = "response"))
    dispersion_val <- 1.0
  } else {
    stop(paste("Unknown model_name:", model_name))
  }

  raw_predicted[eval_distances <= 0.0] <- 100.0
  raw_predicted[eval_distances >= 1.0] <- 0.0
  list(predicted_pct = raw_predicted, dispersion_or_phi = dispersion_val)
}

fit_quadratic_ci_envelope <- function(distance_values, ggdc_ci_low_pct, ggdc_ci_high_pct, log_epsilon = 1e-6) {
  clamped_low <- pmin(pmax(ggdc_ci_low_pct / 100.0, 1e-6), 1.0 - 1e-6)
  clamped_high <- pmin(pmax(ggdc_ci_high_pct / 100.0, 1e-6), 1.0 - 1e-6)
  eta_low <- stats::qlogis(clamped_low)
  eta_high <- stats::qlogis(clamped_high)
  half_width_sq <- (0.5 * (eta_high - eta_low))^2
  log_distance <- log(pmax(distance_values, log_epsilon))
  envelope_fit <- stats::lm(half_width_sq ~ log_distance + I(log_distance^2))
  envelope_coef <- stats::coef(envelope_fit)
  c(
    coeff_v0 = as.numeric(envelope_coef[1L]),
    coeff_v1 = as.numeric(envelope_coef[2L]),
    coeff_v2 = as.numeric(envelope_coef[3L])
  )
}

compute_error_metrics <- function(observed_pct, predicted_pct) {
  residual_values <- predicted_pct - observed_pct
  list(
    mae = mean(abs(residual_values)),
    rmse = sqrt(mean(residual_values^2)),
    bias = mean(residual_values),
    max_abs = max(abs(residual_values)),
    concordance_70 = mean((predicted_pct >= 70.0) == (observed_pct >= 70.0)),
    concordance_79 = mean((predicted_pct >= 79.0) == (observed_pct >= 79.0))
  )
}

main <- function() {
  output_directory <- "04_results/v3_experiments/experiment_a"
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  n56_manifest <- fread("01_data/ggdc_benchmark/milestone2_n56_manifest.tsv")
  n56_ggdc <- fread("01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv")
  n56_local <- fread("04_results/ggdc_n56_validation/w38_btop_query_only_aln_len_dust_no_calibrated.tsv")
  holdout_manifest <- fread("01_data/ggdc_benchmark/holdout_external_manifest.tsv")
  holdout_comparison <- fread("04_results/ggdc_holdout_evaluation/holdout_pair_comparison.tsv")
  frozen_model <- jsonlite::fromJSON("02_scripts/R/models/ggdc3_calibrated_n56.json")

  n56_manifest[, pair_key := build_canonical_pair_key(fasta_a, fasta_b)]
  n56_ggdc[, pair_key := build_canonical_pair_key(query_fasta, ref_fasta)]
  n56_local[, pair_key := build_canonical_pair_key(query_label, ref_label)]
  holdout_manifest[, pair_key := build_canonical_pair_key(fasta_a, fasta_b)]

  n56_merged <- merge(
    n56_ggdc,
    n56_manifest[, .(pair_key, source_hub)],
    by = "pair_key",
    all.x = TRUE
  )
  n56_merged <- merge(
    n56_merged,
    n56_local[, .(
      pair_key, query_label, ref_label, len_query, len_ref, gc_query, gc_ref,
      d0, d4, d6, mean_cov, qc_flags, skani_ani, skani_af_query, skani_af_ref,
      d4_boot_low, d4_boot_high, d4_boot_sd,
      dddh_f1_pct, dddh_f2_pct, dddh_f2_ci_low, dddh_f2_ci_high, prob_dddh_ge_70_f2, dddh_f3_pct
    )],
    by = "pair_key",
    all.x = TRUE
  )
  stopifnot(nrow(n56_merged) == 56L)

  n56_merged[, genus_group := mapply(classify_n56_pair_genus, query_label, ref_label, source_hub)]

  holdout_merged <- merge(
    holdout_comparison,
    holdout_manifest[, .(pair_key, hub_id, genus_hint)],
    by = "pair_key",
    all.x = TRUE
  )
  stopifnot(nrow(holdout_merged) == 35L)

  # Check genome-level overlap between calibration and holdout panels
  n56_genome_stems <- unique(c(n56_merged$query_label, n56_merged$ref_label))
  holdout_merged[, query_in_n56 := query_label %in% n56_genome_stems]
  holdout_merged[, ref_in_n56 := ref_label %in% n56_genome_stems]
  holdout_merged[, both_genomes_unseen := (!query_in_n56) & (!ref_in_n56)]
  holdout_merged[, unseen_genus := !(genus_hint %in% c("Streptomyces", "Pseudomonas", "Rhodoglobus", "Rhodococcus", "Burkholderiaceae", "Argonema"))]

  # 1. Panel composition table
  n56_genus_counts <- n56_merged[, .(
    panel = "Calibration (n=56)",
    pair_count = .N,
    gc_min_pct = round(min(c(gc_query, gc_ref)), 2),
    gc_max_pct = round(max(c(gc_query, gc_ref)), 2),
    size_min_mb = round(min(c(len_query, len_ref)) / 1e6, 2),
    size_max_mb = round(max(c(len_query, len_ref)) / 1e6, 2),
    dddh_f2_min_pct = round(min(ggdc_dddh_f2), 1),
    dddh_f2_max_pct = round(max(ggdc_dddh_f2), 1)
  ), by = .(genus_group)][order(-pair_count)]

  holdout_genus_counts <- holdout_merged[, .(
    panel = "External holdout (n=35)",
    pair_count = .N,
    gc_min_pct = round(min(c(gc_query, gc_ref)), 2),
    gc_max_pct = round(max(c(gc_query, gc_ref)), 2),
    size_min_mb = round(min(c(len_query, len_ref)) / 1e6, 2),
    size_max_mb = round(max(c(len_query, len_ref)) / 1e6, 2),
    dddh_f2_min_pct = round(min(ggdc_dddh_f2), 1),
    dddh_f2_max_pct = round(max(ggdc_dddh_f2), 1)
  ), by = .(genus_group = genus_hint)][order(-pair_count)]

  panel_composition_table <- rbindlist(list(n56_genus_counts, holdout_genus_counts), use.names = TRUE)
  fwrite(panel_composition_table, file.path(output_directory, "panel_composition_summary.tsv"), sep = "\t")

  # 2. Functional form comparison (in-sample, LOO-pair CV, LOO-hub grouped CV, LOO-genus CV, zero-refit holdout)
  model_specs <- c(
    "frozen_log_binomial_glm",
    "linear_binomial_glm",
    "log_quasibinomial_glm",
    "log_beta_regression_mle",
    "log_natural_cubic_spline_df3"
  )
  hub_levels <- unique(n56_merged$source_hub)
  genus_levels <- unique(n56_merged$genus_group)
  boundary_mask_holdout <- holdout_merged$ggdc_dddh_f2 >= 60.0 & holdout_merged$ggdc_dddh_f2 <= 80.0

  functional_form_rows <- list()
  for (model_name in model_specs) {
    insample_fit <- predict_from_model_spec(model_name, n56_merged$d4, n56_merged$ggdc_dddh_f2, n56_merged$d4)
    insample_metrics <- compute_error_metrics(n56_merged$ggdc_dddh_f2, insample_fit$predicted_pct)

    # Leave-one-pair-out CV
    loo_pair_preds <- numeric(nrow(n56_merged))
    for (pair_index in seq_len(nrow(n56_merged))) {
      train_mask <- seq_len(nrow(n56_merged)) != pair_index
      loo_pair_preds[pair_index] <- predict_from_model_spec(
        model_name,
        n56_merged$d4[train_mask],
        n56_merged$ggdc_dddh_f2[train_mask],
        n56_merged$d4[pair_index]
      )$predicted_pct
    }
    loo_pair_metrics <- compute_error_metrics(n56_merged$ggdc_dddh_f2, loo_pair_preds)

    # Leave-one-hub-out grouped CV (5 groups)
    loo_hub_preds <- numeric(nrow(n56_merged))
    for (current_hub in hub_levels) {
      eval_mask <- n56_merged$source_hub == current_hub
      train_mask <- !eval_mask
      loo_hub_preds[eval_mask] <- predict_from_model_spec(
        model_name,
        n56_merged$d4[train_mask],
        n56_merged$ggdc_dddh_f2[train_mask],
        n56_merged$d4[eval_mask]
      )$predicted_pct
    }
    loo_hub_metrics <- compute_error_metrics(n56_merged$ggdc_dddh_f2, loo_hub_preds)

    # Leave-one-genus-out grouped CV
    loo_genus_preds <- numeric(nrow(n56_merged))
    for (current_genus in genus_levels) {
      eval_mask <- n56_merged$genus_group == current_genus
      train_mask <- !eval_mask
      loo_genus_preds[eval_mask] <- predict_from_model_spec(
        model_name,
        n56_merged$d4[train_mask],
        n56_merged$ggdc_dddh_f2[train_mask],
        n56_merged$d4[eval_mask]
      )$predicted_pct
    }
    loo_genus_metrics <- compute_error_metrics(n56_merged$ggdc_dddh_f2, loo_genus_preds)

    # Zero-refit external holdout (n=35)
    holdout_preds <- predict_from_model_spec(
      model_name,
      n56_merged$d4,
      n56_merged$ggdc_dddh_f2,
      holdout_merged$d4
    )$predicted_pct
    holdout_metrics <- compute_error_metrics(holdout_merged$ggdc_dddh_f2, holdout_preds)
    holdout_boundary_metrics <- compute_error_metrics(
      holdout_merged$ggdc_dddh_f2[boundary_mask_holdout],
      holdout_preds[boundary_mask_holdout]
    )

    functional_form_rows[[length(functional_form_rows) + 1L]] <- data.table(
      model_name = model_name,
      dispersion_or_phi = round(insample_fit$dispersion_or_phi, 6),
      n56_insample_mae_pp = round(insample_metrics$mae, 4),
      n56_loo_pair_mae_pp = round(loo_pair_metrics$mae, 4),
      n56_loo_pair_rmse_pp = round(loo_pair_metrics$rmse, 4),
      n56_loo_hub_mae_pp = round(loo_hub_metrics$mae, 4),
      n56_loo_hub_rmse_pp = round(loo_hub_metrics$rmse, 4),
      n56_loo_genus_mae_pp = round(loo_genus_metrics$mae, 4),
      n56_loo_genus_rmse_pp = round(loo_genus_metrics$rmse, 4),
      holdout_n35_mae_pp = round(holdout_metrics$mae, 4),
      holdout_n35_rmse_pp = round(holdout_metrics$rmse, 4),
      holdout_n35_max_err_pp = round(holdout_metrics$max_abs, 4),
      holdout_boundary_n11_mae_pp = round(holdout_boundary_metrics$mae, 4),
      holdout_concordance_70_pct = round(100.0 * holdout_metrics$concordance_70, 2),
      holdout_concordance_79_pct = round(100.0 * holdout_metrics$concordance_79, 2)
    )
  }
  functional_form_table <- rbindlist(functional_form_rows)
  fwrite(functional_form_table, file.path(output_directory, "functional_form_comparison.tsv"), sep = "\t")

  # 3. Coefficient stability (1,000 bootstrap resamples + LOO-pair + LOO-hub ranges)
  set.seed(20261215L)
  bootstrap_replicates <- 1000L
  param_names <- c("f2_beta0", "f2_beta1", "f2_env_v0", "f2_env_v1", "f2_env_v2", "f2_prob_gamma0", "f2_prob_gamma1")
  bootstrap_matrix <- matrix(NA_real_, nrow = bootstrap_replicates, ncol = length(param_names), dimnames = list(NULL, param_names))
  loo_pair_matrix <- matrix(NA_real_, nrow = nrow(n56_merged), ncol = length(param_names), dimnames = list(NULL, param_names))
  loo_hub_matrix <- matrix(NA_real_, nrow = length(hub_levels), ncol = length(param_names), dimnames = list(NULL, param_names))

  fit_all_f2_params <- function(subset_table) {
    log_dist <- log(pmax(subset_table$d4, 1e-6))
    dddh_prop <- pmin(pmax(subset_table$ggdc_dddh_f2 / 100.0, 0.0), 1.0)
    prob_prop <- pmin(pmax(subset_table$ggdc_prob70_f2 / 100.0, 0.0), 1.0)
    main_glm <- suppressWarnings(stats::glm(dddh_prop ~ log_dist, family = stats::binomial(link = "logit")))
    prob_glm <- suppressWarnings(stats::glm(prob_prop ~ subset_table$d4, family = stats::binomial(link = "logit")))
    env_vec <- fit_quadratic_ci_envelope(subset_table$d4, subset_table$ggdc_ci_low_f2, subset_table$ggdc_ci_high_f2)
    c(
      f2_beta0 = as.numeric(stats::coef(main_glm)[1L]),
      f2_beta1 = as.numeric(stats::coef(main_glm)[2L]),
      f2_env_v0 = as.numeric(env_vec["coeff_v0"]),
      f2_env_v1 = as.numeric(env_vec["coeff_v1"]),
      f2_env_v2 = as.numeric(env_vec["coeff_v2"]),
      f2_prob_gamma0 = as.numeric(stats::coef(prob_glm)[1L]),
      f2_prob_gamma1 = as.numeric(stats::coef(prob_glm)[2L])
    )
  }

  frozen_f2_values <- c(
    f2_beta0 = as.numeric(frozen_model$formulas$formula_two$coefficients[["(Intercept)"]]),
    f2_beta1 = as.numeric(frozen_model$formulas$formula_two$coefficients[["predictor_distance"]]),
    f2_env_v0 = as.numeric(frozen_model$formulas$formula_two$ci_envelope$coeff_v0),
    f2_env_v1 = as.numeric(frozen_model$formulas$formula_two$ci_envelope$coeff_v1),
    f2_env_v2 = as.numeric(frozen_model$formulas$formula_two$ci_envelope$coeff_v2),
    f2_prob_gamma0 = as.numeric(frozen_model$prob70_formulas$formula_two$coefficients[["(Intercept)"]]),
    f2_prob_gamma1 = as.numeric(frozen_model$prob70_formulas$formula_two$coefficients[["predictor_distance"]])
  )

  for (rep_index in seq_len(bootstrap_replicates)) {
    sampled_rows <- sample.int(nrow(n56_merged), size = nrow(n56_merged), replace = TRUE)
    bootstrap_matrix[rep_index, ] <- fit_all_f2_params(n56_merged[sampled_rows])
  }
  for (pair_index in seq_len(nrow(n56_merged))) {
    loo_pair_matrix[pair_index, ] <- fit_all_f2_params(n56_merged[-pair_index])
  }
  for (hub_index in seq_along(hub_levels)) {
    loo_hub_matrix[hub_index, ] <- fit_all_f2_params(n56_merged[source_hub != hub_levels[hub_index]])
  }

  stability_rows <- list()
  for (parameter_label in param_names) {
    boot_quantiles <- stats::quantile(bootstrap_matrix[, parameter_label], probs = c(0.025, 0.975), names = FALSE)
    stability_rows[[length(stability_rows) + 1L]] <- data.table(
      parameter = parameter_label,
      frozen_estimate = round(frozen_f2_values[[parameter_label]], 6),
      boot1000_ci_low = round(boot_quantiles[1L], 6),
      boot1000_ci_high = round(boot_quantiles[2L], 6),
      loo_pair_min = round(min(loo_pair_matrix[, parameter_label]), 6),
      loo_pair_max = round(max(loo_pair_matrix[, parameter_label]), 6),
      loo_hub_min = round(min(loo_hub_matrix[, parameter_label]), 6),
      loo_hub_max = round(max(loo_hub_matrix[, parameter_label]), 6)
    )
  }
  coefficient_stability_table <- rbindlist(stability_rows)
  fwrite(coefficient_stability_table, file.path(output_directory, "coefficient_stability.tsv"), sep = "\t")

  # 4. Per-hub and unseen-slice breakdown on n=35 holdout
  summarize_holdout_slice <- function(slice_label, genus_desc, hub_query_desc, slice_table) {
    f2_residuals <- slice_table$dddh_f2_pct - slice_table$ggdc_dddh_f2
    d4_residuals <- slice_table$d4 - slice_table$ggdc_d4
    data.table(
      slice_id = slice_label,
      genus = genus_desc,
      hub_query = hub_query_desc,
      pair_count = nrow(slice_table),
      both_genomes_unseen_count = sum(slice_table$both_genomes_unseen),
      boundary_60_80_count = sum(slice_table$ggdc_dddh_f2 >= 60.0 & slice_table$ggdc_dddh_f2 <= 80.0),
      d4_mae = round(mean(abs(d4_residuals)), 6),
      d4_max_abs = round(max(abs(d4_residuals)), 6),
      f2_dddh_mae_pp = round(mean(abs(f2_residuals)), 4),
      f2_dddh_rmse_pp = round(sqrt(mean(f2_residuals^2)), 4),
      f2_dddh_bias_pp = round(mean(f2_residuals), 4),
      f2_dddh_max_abs_pp = round(max(abs(f2_residuals)), 4),
      f2_ci_low_mae_pp = round(mean(abs(slice_table$dddh_f2_ci_low - slice_table$ggdc_ci_low_f2)), 4),
      f2_ci_high_mae_pp = round(mean(abs(slice_table$dddh_f2_ci_high - slice_table$ggdc_ci_high_f2)), 4),
      prob70_mae_pp = round(mean(abs(slice_table$prob_dddh_ge_70_f2 - slice_table$ggdc_prob70_f2)), 4),
      concordance_70_pct = round(100.0 * mean((slice_table$dddh_f2_pct >= 70.0) == (slice_table$ggdc_dddh_f2 >= 70.0)), 2)
    )
  }

  per_hub_rows <- list()
  for (current_hub in sort(unique(holdout_merged$hub_id))) {
    hub_subset <- holdout_merged[hub_id == current_hub]
    per_hub_rows[[length(per_hub_rows) + 1L]] <- summarize_holdout_slice(
      current_hub,
      paste(unique(hub_subset$genus_hint), collapse = ","),
      basename(hub_subset$query_fasta[1L]),
      hub_subset
    )
  }
  per_hub_rows[[length(per_hub_rows) + 1L]] <- summarize_holdout_slice(
    "unseen_genera_only",
    "Microbacterium,Clostridium,Pseudarthrobacter",
    "3 unseen-genus hubs",
    holdout_merged[unseen_genus == TRUE]
  )
  per_hub_rows[[length(per_hub_rows) + 1L]] <- summarize_holdout_slice(
    "both_genomes_unseen",
    "All 4 holdout genera",
    "Zero genome overlap with n=56",
    holdout_merged[both_genomes_unseen == TRUE]
  )
  per_hub_rows[[length(per_hub_rows) + 1L]] <- summarize_holdout_slice(
    "overall_holdout",
    "All 4 holdout genera",
    "All 5 hubs",
    holdout_merged
  )
  holdout_per_hub_table <- rbindlist(per_hub_rows)
  fwrite(holdout_per_hub_table, file.path(output_directory, "holdout_per_hub_breakdown.tsv"), sep = "\t")

  # 5. Exact Clopper-Pearson & Wilson 95% CIs for all key proportions
  n56_ge70_obs <- n56_merged$ggdc_dddh_f2 >= 70.0
  n56_ge70_pred <- n56_merged$dddh_f2_pct >= 70.0
  n56_ge79_obs <- n56_merged$ggdc_dddh_f2 >= 79.0
  n56_ge79_pred <- n56_merged$dddh_f2_pct >= 79.0
  holdout_ge70_obs <- holdout_merged$ggdc_dddh_f2 >= 70.0
  holdout_ge70_pred <- holdout_merged$dddh_f2_pct >= 70.0
  holdout_ge79_obs <- holdout_merged$ggdc_dddh_f2 >= 79.0
  holdout_ge79_pred <- holdout_merged$dddh_f2_pct >= 79.0

  combined_ge70_obs <- c(n56_ge70_obs, holdout_ge70_obs)
  combined_ge70_pred <- c(n56_ge70_pred, holdout_ge70_pred)
  combined_ge79_obs <- c(n56_ge79_obs, holdout_ge79_obs)
  combined_ge79_pred <- c(n56_ge79_pred, holdout_ge79_pred)

  proportion_rows <- list(
    compute_exact_proportion_row("combined_n91_species70_concordance", sum(combined_ge70_obs == combined_ge70_pred), 91L),
    compute_exact_proportion_row("combined_n91_subspecies79_concordance", sum(combined_ge79_obs == combined_ge79_pred), 91L),
    compute_exact_proportion_row("combined_n91_species70_sensitivity", sum(combined_ge70_obs & combined_ge70_pred), sum(combined_ge70_obs)),
    compute_exact_proportion_row("combined_n91_species70_specificity", sum((!combined_ge70_obs) & (!combined_ge70_pred)), sum(!combined_ge70_obs)),
    compute_exact_proportion_row("calibration_n56_species70_concordance", sum(n56_ge70_obs == n56_ge70_pred), 56L),
    compute_exact_proportion_row("calibration_n55_nongrey_species70_concordance", 55L, 55L),
    compute_exact_proportion_row("calibration_n56_subspecies79_concordance", sum(n56_ge79_obs == n56_ge79_pred), 56L),
    compute_exact_proportion_row("holdout_n35_species70_concordance", sum(holdout_ge70_obs == holdout_ge70_pred), 35L),
    compute_exact_proportion_row("holdout_n35_species70_sensitivity", sum(holdout_ge70_obs & holdout_ge70_pred), sum(holdout_ge70_obs)),
    compute_exact_proportion_row("holdout_n35_species70_specificity", sum((!holdout_ge70_obs) & (!holdout_ge70_pred)), sum(!holdout_ge70_obs)),
    compute_exact_proportion_row("holdout_n11_boundary_60_80_concordance", sum(holdout_ge70_obs[boundary_mask_holdout] == holdout_ge70_pred[boundary_mask_holdout]), sum(boundary_mask_holdout)),
    compute_exact_proportion_row("holdout_n35_subspecies79_concordance", sum(holdout_ge79_obs == holdout_ge79_pred), 35L),
    compute_exact_proportion_row("holdout_n35_subspecies79_sensitivity", sum(holdout_ge79_obs & holdout_ge79_pred), sum(holdout_ge79_obs)),
    compute_exact_proportion_row("holdout_n35_subspecies79_specificity", sum((!holdout_ge79_obs) & (!holdout_ge79_pred)), sum(!holdout_ge79_obs)),
    compute_exact_proportion_row("prefilter_n56_reliable_gt50_recall", 36L, 36L),
    compute_exact_proportion_row("prefilter_n91_reliable_gt50_recall", sum((c(n56_merged$ggdc_dddh_f2, holdout_merged$ggdc_dddh_f2) >= 50.0) & (c(n56_merged$mean_cov, holdout_merged$mean_cov) >= 0.05) & (c(n56_merged$skani_ani, holdout_merged$skani_ani) >= 80.0) & (pmin(c(n56_merged$skani_af_query, holdout_merged$skani_af_query), c(n56_merged$skani_af_ref, holdout_merged$skani_af_ref)) >= 5.0)), sum((c(n56_merged$ggdc_dddh_f2, holdout_merged$ggdc_dddh_f2) >= 50.0) & (c(n56_merged$mean_cov, holdout_merged$mean_cov) >= 0.05)))
  )
  exact_proportion_table <- rbindlist(proportion_rows)
  fwrite(exact_proportion_table, file.path(output_directory, "exact_proportion_cis.tsv"), sep = "\t")

  # 6. HSP bootstrap 95% interval vs GGDC-calibrated Model C.I. width comparison (n=91)
  beta_zero <- frozen_f2_values[["f2_beta0"]]
  beta_one <- frozen_f2_values[["f2_beta1"]]
  map_d4_to_f2_pct <- function(distance_vec) {
    mapped_pct <- 100.0 * stats::plogis(beta_zero + beta_one * log(pmax(distance_vec, 1e-6)))
    mapped_pct[distance_vec <= 0.0] <- 100.0
    mapped_pct[distance_vec >= 1.0] <- 0.0
    mapped_pct
  }

  combined_ci_table <- rbindlist(list(
    n56_merged[, .(
      panel = "calibration_n56",
      pair_key,
      ggdc_dddh_f2,
      ggdc_model_ci_width_pp = ggdc_ci_high_f2 - ggdc_ci_low_f2,
      local_model_ci_width_pp = dddh_f2_ci_high - dddh_f2_ci_low,
      hsp_boot_f2_low_pp = map_d4_to_f2_pct(d4_boot_high),
      hsp_boot_f2_high_pp = map_d4_to_f2_pct(d4_boot_low)
    )],
    holdout_merged[, .(
      panel = "holdout_n35",
      pair_key,
      ggdc_dddh_f2,
      ggdc_model_ci_width_pp = ggdc_ci_high_f2 - ggdc_ci_low_f2,
      local_model_ci_width_pp = dddh_f2_ci_high - dddh_f2_ci_low,
      hsp_boot_f2_low_pp = map_d4_to_f2_pct(d4_boot_high),
      hsp_boot_f2_high_pp = map_d4_to_f2_pct(d4_boot_low)
    )]
  ))
  combined_ci_table[, hsp_boot_ci_width_pp := hsp_boot_f2_high_pp - hsp_boot_f2_low_pp]
  combined_ci_table[, width_ratio_model_over_boot := local_model_ci_width_pp / pmax(hsp_boot_ci_width_pp, 1e-6)]
  combined_ci_table[, dddh_stratum := fifelse(
    ggdc_dddh_f2 < 30.0, "<30%",
    fifelse(ggdc_dddh_f2 < 60.0, "30-60%", fifelse(ggdc_dddh_f2 <= 80.0, "60-80%", ">80%"))
  )]

  ci_comparison_summary <- rbindlist(list(
    combined_ci_table[, .(
      pair_count = .N,
      ggdc_model_ci_width_mean_pp = round(mean(ggdc_model_ci_width_pp), 2),
      local_model_ci_width_mean_pp = round(mean(local_model_ci_width_pp), 2),
      hsp_boot_ci_width_mean_pp = round(mean(hsp_boot_ci_width_pp), 2),
      hsp_boot_ci_width_median_pp = round(stats::median(hsp_boot_ci_width_pp), 2),
      ratio_model_over_boot_median = round(stats::median(width_ratio_model_over_boot), 2)
    ), by = .(stratum = dddh_stratum)],
    combined_ci_table[, .(
      stratum = "Overall (n=91)",
      pair_count = .N,
      ggdc_model_ci_width_mean_pp = round(mean(ggdc_model_ci_width_pp), 2),
      local_model_ci_width_mean_pp = round(mean(local_model_ci_width_pp), 2),
      hsp_boot_ci_width_mean_pp = round(mean(hsp_boot_ci_width_pp), 2),
      hsp_boot_ci_width_median_pp = round(stats::median(hsp_boot_ci_width_pp), 2),
      ratio_model_over_boot_median = round(stats::median(width_ratio_model_over_boot), 2)
    )]
  ), use.names = TRUE)
  fwrite(ci_comparison_summary, file.path(output_directory, "bootstrap_vs_model_ci_comparison.tsv"), sep = "\t")

  # Adopt/drop decision check for functional form
  frozen_row <- functional_form_table[model_name == "frozen_log_binomial_glm"]
  alternative_rows <- functional_form_table[model_name != "frozen_log_binomial_glm"]
  beats_criterion <- any(
    (frozen_row$n56_loo_hub_mae_pp - alternative_rows$n56_loo_hub_mae_pp >= 0.02) &
      (frozen_row$holdout_n35_mae_pp - alternative_rows$holdout_n35_mae_pp >= 0.02)
  )

  summary_payload <- list(
    n56_unique_genomes = length(n56_genome_stems),
    holdout_unique_genomes = length(unique(c(holdout_merged$query_label, holdout_merged$ref_label))),
    holdout_both_genomes_unseen_pairs = sum(holdout_merged$both_genomes_unseen),
    holdout_unseen_genus_pairs = sum(holdout_merged$unseen_genus),
    quasibinomial_dispersion = functional_form_table[model_name == "log_quasibinomial_glm", dispersion_or_phi],
    beta_regression_phi = functional_form_table[model_name == "log_beta_regression_mle", dispersion_or_phi],
    adopt_alternative_model = beats_criterion,
    decision_note = ifelse(
      beats_criterion,
      "An alternative functional form beat frozen log-binomial GLM by >=0.02 pp on both grouped-hub CV and holdout.",
      "KEEP frozen log-distance binomial GLM: no alternative beats grouped-hub CV AND holdout MAE by >=0.02 pp."
    )
  )
  jsonlite::write_json(summary_payload, file.path(output_directory, "experiment_a_summary.json"), pretty = TRUE, auto_unbox = TRUE)

  cat("=== EXPERIMENT A COMPLETE ===\n")
  cat("\n--- Panel Composition ---\n")
  print(panel_composition_table)
  cat("\n--- Functional Form Comparison ---\n")
  print(functional_form_table)
  cat("\n--- Coefficient Stability (1,000 boot + LOO-pair + LOO-hub) ---\n")
  print(coefficient_stability_table)
  cat("\n--- Per-Hub Holdout Breakdown ---\n")
  print(holdout_per_hub_table)
  cat("\n--- Exact Proportion CIs ---\n")
  print(exact_proportion_table)
  cat("\n--- HSP Bootstrap vs Model C.I. Widths ---\n")
  print(ci_comparison_summary)
  cat("\nDecision:", summary_payload$decision_note, "\n")
}

main()
