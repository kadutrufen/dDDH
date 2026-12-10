#!/usr/bin/env Rscript
# calibrate_dddh.R — Statistical GLM calibration from GBDP distances (d0, d4, d6) to dDDH% & GGDC-matched Model C.I.s.
#
# TODO_VERIFY_FROM_LITERATURE:
#   Meier-Kolthoff et al. (2013, BMC Bioinformatics 14:60; Additional file 1 CSV)
#   used empirical wet-lab DDH benchmark datasets to train spline / binomial GLM
#   models rather than publishing universal static GGDC 2.1/3.0 server weights,
#   and GGDC 3.0 (Meier-Kolthoff et al. 2022, Nucl Acids Res 50:W210-W215) does
#   not publish server formula coefficients verbatim. Therefore no unverified GLM
#   coefficients are hardcoded inline here; empirically verified models can be
#   trained via `--mode fit` or loaded from 02_scripts/R/models/ggdc3_calibrated_n56.rds.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
  library(splines)
})

option_list <- list(
  make_option("--mode", type = "character", default = "stub-check",
              help = "Mode: stub-check | fit | predict [default: %default]"),
  make_option("--local-tsv", type = "character", default = NULL,
              help = "Input TSV produced by dddh-core"),
  make_option("--benchmark-tsv", type = "character", default = NULL,
              help = "GGDC 3.0 benchmark TSV/CSV for empirical calibration (fit mode)"),
  make_option("--manifest-json", type = "character", default = NULL,
              help = "Optional dddh-core run manifest JSON to record aligner parameter provenance (fit mode)"),
  make_option("--model-rds", type = "character", default = NULL,
              help = "Path to calibration .rds model (output in fit mode, input in predict mode)"),
  make_option("--out-tsv", type = "character", default = NULL,
              help = "Output TSV path (stub-check / predict mode)"),
  make_option("--out-json", type = "character", default = NULL,
              help = "Calibration fit summary JSON path (fit mode)"),
  make_option("--emit-loocv-tsv", type = "character", default = NULL,
              help = "Optional output TSV containing exact Leave-One-Out CV predictions in fit mode"),
  make_option("--boot-reps", type = "integer", default = 200L,
              help = "Bootstrap replicates for empirical calibration diagnostics [default: %default]"),
  make_option("--transform", type = "character", default = "log",
              help = "Distance predictor transform for Formula 1/2/3 GLM: log | linear [default: %default]"),
  make_option("--log-eps", type = "double", default = 1e-6,
              help = "Lower distance floor before log(d) when --transform log [default: %default]"),
  make_option("--calibration-label", type = "character", default = NULL,
              help = "Optional calibration status label saved in model .rds [default: EMPIRICAL_BENCHMARK_FIT]"),
  make_option("--seed", type = "integer", default = 20261204L,
              help = "RNG seed for reproducible bootstrap [default: %default]")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (!cli_options$transform %in% c("log", "linear")) {
  stop("--transform must be 'log' or 'linear'.")
}
if (!is.finite(cli_options$`log-eps`) || cli_options$`log-eps` <= 0.0 || cli_options$`log-eps` >= 0.1) {
  stop("--log-eps must be in (0.0, 0.1).")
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

compute_predictor_values <- function(distance_vector, transform_mode, log_epsilon) {
  numeric_distances <- as.numeric(distance_vector)
  if (transform_mode == "log") {
    log(pmax(numeric_distances, log_epsilon))
  } else {
    numeric_distances
  }
}

detach_glm_environment <- function(glm_object) {
  if (is.null(glm_object)) return(NULL)
  if (!is.null(glm_object$formula)) {
    environment(glm_object$formula) <- globalenv()
  }
  if (!is.null(glm_object$terms)) {
    attr(glm_object$terms, ".Environment") <- globalenv()
  }
  if (!is.null(glm_object$model) && !is.null(attr(glm_object$model, "terms"))) {
    attr(attr(glm_object$model, "terms"), ".Environment") <- globalenv()
  }
  glm_object
}

fit_confidence_interval_envelope_weights <- function(distance_vec, low_pct_vec, high_pct_vec, transform_mode, log_epsilon) {
  valid_indices <- which(
    is.finite(distance_vec) &
      distance_vec > 0.0 &
      distance_vec < 1.0 &
      is.finite(low_pct_vec) &
      is.finite(high_pct_vec) &
      high_pct_vec >= low_pct_vec
  )
  if (length(valid_indices) < 5L) {
    return(NULL)
  }
  predictor_values <- compute_predictor_values(distance_vec[valid_indices], transform_mode, log_epsilon)
  if (length(unique(predictor_values)) < 2L) {
    return(NULL)
  }
  low_prop <- pmin(pmax(low_pct_vec[valid_indices] / 100.0, 1e-6), 1.0 - 1e-6)
  high_prop <- pmin(pmax(high_pct_vec[valid_indices] / 100.0, 1e-6), 1.0 - 1e-6)
  half_width_sq <- (0.5 * (qlogis(high_prop) - qlogis(low_prop)))^2

  variance_lm <- tryCatch(
    stats::lm(half_width_sq ~ predictor_values + I(predictor_values^2)),
    error = function(fit_error) NULL
  )
  if (is.null(variance_lm)) {
    return(NULL)
  }
  raw_coeffs <- as.numeric(stats::coef(variance_lm))
  if (length(raw_coeffs) < 3L) {
    raw_coeffs <- c(raw_coeffs, rep(0.0, 3L - length(raw_coeffs)))
  }
  raw_coeffs[!is.finite(raw_coeffs)] <- 0.0
  list(
    coeff_v0 = raw_coeffs[1L],
    coeff_v1 = raw_coeffs[2L],
    coeff_v2 = raw_coeffs[3L],
    n_envelope_train = length(valid_indices)
  )
}

evaluate_envelope_half_width <- function(predictor_values, ci_envelope) {
  variance_est <- ci_envelope$coeff_v0 +
    ci_envelope$coeff_v1 * predictor_values +
    ci_envelope$coeff_v2 * (predictor_values^2)
  sqrt(pmax(variance_est, 1e-8))
}

predict_glm_with_boundary <- function(
  glm_model,
  distance_vector,
  transform_mode,
  log_epsilon,
  ci_envelope = NULL
) {
  numeric_distances <- as.numeric(distance_vector)
  value_count <- length(numeric_distances)
  estimate_pct <- rep(NA_real_, value_count)
  ci_low_pct <- rep(NA_real_, value_count)
  ci_high_pct <- rep(NA_real_, value_count)

  zero_mask <- is.finite(numeric_distances) & (numeric_distances <= 0.0)
  one_mask <- is.finite(numeric_distances) & (numeric_distances >= 1.0)
  interior_mask <- is.finite(numeric_distances) & !zero_mask & !one_mask

  if (any(zero_mask)) {
    estimate_pct[zero_mask] <- 100.0
    ci_low_pct[zero_mask] <- 100.0
    ci_high_pct[zero_mask] <- 100.0
  }
  if (any(one_mask)) {
    estimate_pct[one_mask] <- 0.0
    ci_low_pct[one_mask] <- 0.0
    ci_high_pct[one_mask] <- 0.0
  }
  if (any(interior_mask)) {
    predictor_values <- compute_predictor_values(
      numeric_distances[interior_mask],
      transform_mode,
      log_epsilon
    )
    prediction_frame <- data.frame(predictor_distance = predictor_values)
    if (!is.null(ci_envelope) && is.finite(ci_envelope$coeff_v0)) {
      linear_predictor <- as.numeric(
        stats::predict(glm_model, newdata = prediction_frame, type = "link")
      )
      half_width_eta <- evaluate_envelope_half_width(predictor_values, ci_envelope)
      estimate_pct[interior_mask] <- plogis(linear_predictor) * 100.0
      ci_low_pct[interior_mask] <- plogis(linear_predictor - half_width_eta) * 100.0
      ci_high_pct[interior_mask] <- plogis(linear_predictor + half_width_eta) * 100.0
    } else {
      link_predictions <- stats::predict(
        glm_model,
        newdata = prediction_frame,
        type = "link",
        se.fit = TRUE
      )
      estimate_pct[interior_mask] <- plogis(link_predictions$fit) * 100.0
      ci_low_pct[interior_mask] <- plogis(link_predictions$fit - 1.96 * link_predictions$se.fit) * 100.0
      ci_high_pct[interior_mask] <- plogis(link_predictions$fit + 1.96 * link_predictions$se.fit) * 100.0
    }
  }
  list(estimate = estimate_pct, ci_low = ci_low_pct, ci_high = ci_high_pct)
}

fit_single_formula_glm <- function(
  merged_table,
  distance_column,
  dddh_column,
  bootstrap_replicates = 200L,
  transform_mode = "log",
  log_epsilon = 1e-6,
  ci_low_column = NULL,
  ci_high_column = NULL
) {
  valid_rows <- merged_table[is.finite(get(distance_column)) & is.finite(get(dddh_column))]
  if (nrow(valid_rows) < 5L) {
    return(NULL)
  }
  raw_distances <- as.numeric(valid_rows[[distance_column]])
  observed_percent <- as.numeric(valid_rows[[dddh_column]])
  has_ci_columns <- !is.null(ci_low_column) &&
    !is.null(ci_high_column) &&
    (ci_low_column %in% names(valid_rows)) &&
    (ci_high_column %in% names(valid_rows))
  observed_ci_low <- if (has_ci_columns) as.numeric(valid_rows[[ci_low_column]]) else rep(NA_real_, nrow(valid_rows))
  observed_ci_high <- if (has_ci_columns) as.numeric(valid_rows[[ci_high_column]]) else rep(NA_real_, nrow(valid_rows))

  select_training_indices <- function(dist_vec) {
    if (transform_mode == "log") {
      interior_indices <- which(dist_vec > 0.0 & dist_vec < 1.0)
      if (length(interior_indices) >= 3L && length(unique(dist_vec[interior_indices])) >= 2L) {
        return(interior_indices)
      }
    }
    seq_along(dist_vec)
  }

  train_indices <- select_training_indices(raw_distances)
  train_distances <- raw_distances[train_indices]
  train_observed <- observed_percent[train_indices]
  modeling_frame <- data.frame(
    predictor_distance = compute_predictor_values(train_distances, transform_mode, log_epsilon),
    response_proportion = pmin(pmax(train_observed / 100.0, 1e-6), 1.0 - 1e-6)
  )

  glm_logit_model <- suppressWarnings(
    glm(
      response_proportion ~ predictor_distance,
      family = quasibinomial(link = "logit"),
      data = modeling_frame
    )
  )
  glm_logit_model <- detach_glm_environment(glm_logit_model)

  spline_logit_model <- tryCatch(
    suppressWarnings(
      glm(
        response_proportion ~ splines::ns(
          predictor_distance,
          df = min(3L, max(1L, length(unique(modeling_frame$predictor_distance)) - 2L))
        ),
        family = quasibinomial(link = "logit"),
        data = modeling_frame
      )
    ),
    error = function(fit_error) NULL
  )
  spline_in_sample_mae_pct <- if (!is.null(spline_logit_model)) {
    mean(abs(as.numeric(
      predict(spline_logit_model, newdata = modeling_frame, type = "response")
    ) * 100.0 - train_observed))
  } else NA_real_

  ci_envelope <- if (has_ci_columns) {
    fit_confidence_interval_envelope_weights(raw_distances, observed_ci_low, observed_ci_high, transform_mode, log_epsilon)
  } else NULL

  in_sample_prediction_bundle <- predict_glm_with_boundary(
    glm_logit_model,
    raw_distances,
    transform_mode,
    log_epsilon,
    ci_envelope = ci_envelope
  )
  prediction_errors <- in_sample_prediction_bundle$estimate - observed_percent

  # Exact Leave-One-Out CV diagnostics (point estimate + Model C.I. envelope)
  total_pairs <- length(raw_distances)
  oof_predictions <- rep(NA_real_, total_pairs)
  oof_ci_low <- rep(NA_real_, total_pairs)
  oof_ci_high <- rep(NA_real_, total_pairs)
  for (leave_index in seq_len(total_pairs)) {
    fold_distances <- raw_distances[-leave_index]
    fold_observed <- observed_percent[-leave_index]
    fold_train_indices <- select_training_indices(fold_distances)
    if (length(fold_train_indices) >= 3L &&
        length(unique(fold_distances[fold_train_indices])) >= 2L) {
      fold_frame <- data.frame(
        predictor_distance = compute_predictor_values(
          fold_distances[fold_train_indices],
          transform_mode,
          log_epsilon
        ),
        response_proportion = pmin(pmax(fold_observed[fold_train_indices] / 100.0, 1e-6), 1.0 - 1e-6)
      )
      fold_glm <- tryCatch(
        suppressWarnings(
          glm(
            response_proportion ~ predictor_distance,
            family = quasibinomial(link = "logit"),
            data = fold_frame
          )
        ),
        error = function(fit_error) NULL
      )
      fold_environment <- if (has_ci_columns) {
        fit_confidence_interval_envelope_weights(
          fold_distances,
          observed_ci_low[-leave_index],
          observed_ci_high[-leave_index],
          transform_mode,
          log_epsilon
        )
      } else NULL
      if (!is.null(fold_glm)) {
        fold_prediction_bundle <- predict_glm_with_boundary(
          fold_glm,
          raw_distances[leave_index],
          transform_mode,
          log_epsilon,
          ci_envelope = fold_environment
        )
        oof_predictions[leave_index] <- fold_prediction_bundle$estimate
        oof_ci_low[leave_index] <- fold_prediction_bundle$ci_low
        oof_ci_high[leave_index] <- fold_prediction_bundle$ci_high
      }
    }
  }
  valid_oof_mask <- is.finite(oof_predictions)
  out_of_fold_differences <- oof_predictions[valid_oof_mask] - observed_percent[valid_oof_mask]
  loo_cv_mae_pct <- if (length(out_of_fold_differences) > 0L) mean(abs(out_of_fold_differences)) else NA_real_
  loo_cv_rmse_pct <- if (length(out_of_fold_differences) > 0L) sqrt(mean(out_of_fold_differences^2)) else NA_real_
  loo_cv_bias_pct <- if (length(out_of_fold_differences) > 0L) mean(out_of_fold_differences) else NA_real_
  out_of_fold_diff_sd <- if (length(out_of_fold_differences) >= 2L) stats::sd(out_of_fold_differences) else NA_real_
  loo_cv_loa_low_pct <- if (is.finite(out_of_fold_diff_sd)) loo_cv_bias_pct - 1.96 * out_of_fold_diff_sd else NA_real_
  loo_cv_loa_high_pct <- if (is.finite(out_of_fold_diff_sd)) loo_cv_bias_pct + 1.96 * out_of_fold_diff_sd else NA_real_

  loo_cv_species_70_concordance <- if (length(out_of_fold_differences) > 0L) {
    mean((observed_percent[valid_oof_mask] >= 70.0) == (oof_predictions[valid_oof_mask] >= 70.0))
  } else NA_real_
  non_grey_mask <- valid_oof_mask & (observed_percent < 65.0 | observed_percent > 75.0)
  loo_cv_species_70_nongrey_n <- sum(non_grey_mask)
  loo_cv_species_70_nongrey_concordance <- if (any(non_grey_mask)) {
    mean((observed_percent[non_grey_mask] >= 70.0) == (oof_predictions[non_grey_mask] >= 70.0))
  } else NA_real_
  loo_cv_subspecies_79_concordance <- if (length(out_of_fold_differences) > 0L) {
    mean((observed_percent[valid_oof_mask] >= 79.0) == (oof_predictions[valid_oof_mask] >= 79.0))
  } else NA_real_

  if (!is.null(ci_envelope)) {
    valid_ci_in <- is.finite(observed_ci_low) & is.finite(observed_ci_high) &
      is.finite(in_sample_prediction_bundle$ci_low) & is.finite(in_sample_prediction_bundle$ci_high)
    valid_ci_oof <- is.finite(observed_ci_low) & is.finite(observed_ci_high) &
      is.finite(oof_ci_low) & is.finite(oof_ci_high)
    ci_envelope$ci_low_in_sample_mae_pct <- if (any(valid_ci_in)) {
      mean(abs(in_sample_prediction_bundle$ci_low[valid_ci_in] - observed_ci_low[valid_ci_in]))
    } else NA_real_
    ci_envelope$ci_high_in_sample_mae_pct <- if (any(valid_ci_in)) {
      mean(abs(in_sample_prediction_bundle$ci_high[valid_ci_in] - observed_ci_high[valid_ci_in]))
    } else NA_real_
    ci_envelope$ci_low_max_abs_err_pct <- if (any(valid_ci_in)) {
      max(abs(in_sample_prediction_bundle$ci_low[valid_ci_in] - observed_ci_low[valid_ci_in]))
    } else NA_real_
    ci_envelope$ci_high_max_abs_err_pct <- if (any(valid_ci_in)) {
      max(abs(in_sample_prediction_bundle$ci_high[valid_ci_in] - observed_ci_high[valid_ci_in]))
    } else NA_real_
    ci_envelope$ci_low_loo_cv_mae_pct <- if (any(valid_ci_oof)) {
      mean(abs(oof_ci_low[valid_ci_oof] - observed_ci_low[valid_ci_oof]))
    } else NA_real_
    ci_envelope$ci_high_loo_cv_mae_pct <- if (any(valid_ci_oof)) {
      mean(abs(oof_ci_high[valid_ci_oof] - observed_ci_high[valid_ci_oof]))
    } else NA_real_
  }

  bootstrap_coefficients <- matrix(NA_real_, nrow = bootstrap_replicates, ncol = 2L)
  train_count <- nrow(modeling_frame)
  for (bootstrap_index in seq_len(bootstrap_replicates)) {
    sampled_indices <- sample.int(train_count, train_count, replace = TRUE)
    bootstrap_frame <- modeling_frame[sampled_indices, , drop = FALSE]
    if (length(unique(bootstrap_frame$predictor_distance)) >= 2L) {
      bootstrap_model <- tryCatch(
        suppressWarnings(
          glm(
            response_proportion ~ predictor_distance,
            family = quasibinomial(link = "logit"),
            data = bootstrap_frame
          )
        ),
        error = function(fit_error) NULL
      )
      if (!is.null(bootstrap_model) &&
          length(coef(bootstrap_model)) == 2L &&
          all(is.finite(coef(bootstrap_model)))) {
        bootstrap_coefficients[bootstrap_index, ] <- coef(bootstrap_model)
      }
    }
  }
  valid_bootstrap_mask <- complete.cases(bootstrap_coefficients)
  coefficient_ci <- if (sum(valid_bootstrap_mask) >= 10L) {
    list(
      intercept_ci = as.numeric(
        quantile(bootstrap_coefficients[valid_bootstrap_mask, 1L], probs = c(0.025, 0.975))
      ),
      slope_ci = as.numeric(
        quantile(bootstrap_coefficients[valid_bootstrap_mask, 2L], probs = c(0.025, 0.975))
      ),
      valid_boot_reps = sum(valid_bootstrap_mask)
    )
  } else {
    list(
      intercept_ci = c(NA_real_, NA_real_),
      slope_ci = c(NA_real_, NA_real_),
      valid_boot_reps = sum(valid_bootstrap_mask)
    )
  }

  list(
    dist_col = distance_column,
    dddh_col = dddh_column,
    transform_mode = transform_mode,
    log_epsilon = log_epsilon,
    n_pairs = total_pairs,
    n_interior_train = train_count,
    glm_model = glm_logit_model,
    ci_envelope = ci_envelope,
    coefficients = as.list(coef(glm_logit_model)),
    bootstrap_ci = coefficient_ci,
    in_sample_mae_pct = mean(abs(prediction_errors)),
    in_sample_rmse_pct = sqrt(mean(prediction_errors^2)),
    loo_cv_mae_pct = loo_cv_mae_pct,
    loo_cv_rmse_pct = loo_cv_rmse_pct,
    loo_cv_bias_pct = loo_cv_bias_pct,
    loo_cv_loa_low_pct = loo_cv_loa_low_pct,
    loo_cv_loa_high_pct = loo_cv_loa_high_pct,
    loo_cv_species_70_concordance = loo_cv_species_70_concordance,
    loo_cv_species_70_nongrey_n = loo_cv_species_70_nongrey_n,
    loo_cv_species_70_nongrey_concordance = loo_cv_species_70_nongrey_concordance,
    loo_cv_subspecies_79_concordance = loo_cv_subspecies_79_concordance,
    spline_in_sample_mae_pct = spline_in_sample_mae_pct,
    oof_predictions = oof_predictions,
    oof_ci_low = oof_ci_low,
    oof_ci_high = oof_ci_high
  )
}

predict_formula_with_confidence_interval <- function(fitted_formula, distance_vector) {
  active_transform <- if (!is.null(fitted_formula$transform_mode)) {
    fitted_formula$transform_mode
  } else {
    "linear"
  }
  active_epsilon <- if (!is.null(fitted_formula$log_epsilon)) {
    fitted_formula$log_epsilon
  } else {
    1e-6
  }
  predict_glm_with_boundary(
    fitted_formula$glm_model,
    distance_vector,
    active_transform,
    active_epsilon,
    ci_envelope = fitted_formula$ci_envelope
  )
}

strip_out_of_fold_vectors_for_rds <- function(fitted_formula) {
  if (is.null(fitted_formula)) return(NULL)
  fitted_formula$oof_predictions <- NULL
  fitted_formula$oof_ci_low <- NULL
  fitted_formula$oof_ci_high <- NULL
  fitted_formula
}

extract_aligner_provenance <- function(manifest_json_path) {
  if (is.null(manifest_json_path) || !nzchar(trimws(manifest_json_path))) {
    return(NULL)
  }
  if (!file.exists(manifest_json_path)) {
    stop(sprintf("--manifest-json file not found: %s", manifest_json_path))
  }
  manifest_object <- fromJSON(manifest_json_path)
  parameter_object <- manifest_object$parameters
  if (is.null(parameter_object)) {
    return(NULL)
  }
  list(
    engine = parameter_object$engine,
    blastn_version = manifest_object$blastn_version,
    task = parameter_object$task,
    word_size = parameter_object$word_size,
    hsp_len_metric = parameter_object$hsp_len_metric,
    trim_mode = parameter_object$trim_mode,
    dust = parameter_object$dust,
    soft_masking = parameter_object$soft_masking,
    evalue = parameter_object$evalue,
    min_hsp_len = parameter_object$min_hsp_len,
    param_hash = parameter_object$param_hash
  )
}

if (is.null(cli_options$`local-tsv`) || !file.exists(cli_options$`local-tsv`)) {
  stop("--local-tsv must point to an existing dddh-core TSV file.")
}

local_pair_table <- fread(cli_options$`local-tsv`)
if (!"status" %in% names(local_pair_table)) local_pair_table[, status := "OK"]
local_pair_table[is.na(status) | !nzchar(trimws(status)), status := "OK"]
if (!"qc_flags" %in% names(local_pair_table)) local_pair_table[, qc_flags := "NONE"]
local_pair_table[is.na(qc_flags) | !nzchar(trimws(qc_flags)), qc_flags := "NONE"]

if (cli_options$mode == "stub-check") {
  is_prefiltered_row <- grepl("^PREFILTERED_", local_pair_table$status)
  local_pair_table[, `:=`(
    dddh_f1_pct = NA_real_,
    dddh_f1_ci_low = NA_real_,
    dddh_f1_ci_high = NA_real_,
    prob_dddh_ge_70_f1 = NA_real_,
    dddh_f2_pct = NA_real_,
    dddh_f2_ci_low = NA_real_,
    dddh_f2_ci_high = NA_real_,
    prob_dddh_ge_70_f2 = NA_real_,
    dddh_f3_pct = NA_real_,
    dddh_f3_ci_low = NA_real_,
    dddh_f3_ci_high = NA_real_,
    prob_dddh_ge_70_f3 = NA_real_,
    species_same_70 = NA,
    subspecies_same_79 = NA,
    borderline_70_flag = NA,
    delta_gc_gt1pct_flag = delta_gc > 1.0,
    low_cov_d4_unreliable_flag = grepl("LOW_COVERAGE_D4_UNRELIABLE", qc_flags, fixed = TRUE),
    skani_high_ani_low_af_flag = grepl("SKANI_HIGH_ANI_LOW_AF", qc_flags, fixed = TRUE),
    calibration_status = ifelse(
      is_prefiltered_row,
      status,
      "UNVERIFIED_STUB_AWAITING_BENCHMARK"
    )
  )]
  if (!is.null(cli_options$`out-tsv`)) {
    dir.create(dirname(cli_options$`out-tsv`), recursive = TRUE, showWarnings = FALSE)
    fwrite(local_pair_table, cli_options$`out-tsv`, sep = "\t", na = "NA")
  }
  cat(sprintf(
    "[calibrate_dddh.R stub-check] Processed %d rows. Calibration status: UNVERIFIED_STUB_AWAITING_BENCHMARK (no GGDC GLM coefficients hardcoded).\n",
    nrow(local_pair_table)
  ))
} else if (cli_options$mode == "fit") {
  if (is.null(cli_options$`benchmark-tsv`) || !file.exists(cli_options$`benchmark-tsv`)) {
    stop("fit mode requires an existing --benchmark-tsv file.")
  }
  if (is.null(cli_options$`model-rds`)) {
    stop("fit mode requires --model-rds output path.")
  }

  set.seed(cli_options$seed)
  benchmark_table <- fread(cli_options$`benchmark-tsv`)

  if ("pair_id" %in% names(benchmark_table) && "pair_id" %in% names(local_pair_table)) {
    merged_table <- merge(
      local_pair_table,
      benchmark_table,
      by = "pair_id",
      suffixes = c("", "_bench")
    )
  } else {
    local_pair_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]
    query_column_name <- if ("query_fasta" %in% names(benchmark_table)) "query_fasta" else "query_label"
    reference_column_name <- if ("ref_fasta" %in% names(benchmark_table)) "ref_fasta" else "ref_label"
    benchmark_table[, .pair_key := build_canonical_pair_key(get(query_column_name), get(reference_column_name))]
    merged_table <- merge(
      local_pair_table,
      benchmark_table,
      by = ".pair_key",
      suffixes = c("", "_bench")
    )
  }

  if ("status" %in% names(merged_table)) {
    merged_table <- merged_table[is.na(status) | status == "OK"]
  }
  if (nrow(merged_table) < 5L) {
    stop(sprintf(
      "Only %d matched pairs between local and benchmark tables; need >= 5 to fit GLM.",
      nrow(merged_table)
    ))
  }

  formula_one_fit <- if ("ggdc_dddh_f1" %in% names(merged_table)) {
    fit_single_formula_glm(
      merged_table, "d0", "ggdc_dddh_f1", cli_options$`boot-reps`,
      transform_mode = cli_options$transform, log_epsilon = cli_options$`log-eps`,
      ci_low_column = "ggdc_ci_low_f1", ci_high_column = "ggdc_ci_high_f1"
    )
  } else NULL
  formula_two_fit <- if ("ggdc_dddh_f2" %in% names(merged_table)) {
    fit_single_formula_glm(
      merged_table, "d4", "ggdc_dddh_f2", cli_options$`boot-reps`,
      transform_mode = cli_options$transform, log_epsilon = cli_options$`log-eps`,
      ci_low_column = "ggdc_ci_low_f2", ci_high_column = "ggdc_ci_high_f2"
    )
  } else NULL
  formula_three_fit <- if ("ggdc_dddh_f3" %in% names(merged_table)) {
    fit_single_formula_glm(
      merged_table, "d6", "ggdc_dddh_f3", cli_options$`boot-reps`,
      transform_mode = cli_options$transform, log_epsilon = cli_options$`log-eps`,
      ci_low_column = "ggdc_ci_low_f3", ci_high_column = "ggdc_ci_high_f3"
    )
  } else NULL

  prob70_f1_fit <- if ("ggdc_prob70_f1" %in% names(merged_table) &&
                       sum(is.finite(merged_table$ggdc_prob70_f1)) >= 5L) {
    fit_single_formula_glm(
      merged_table, "d0", "ggdc_prob70_f1", cli_options$`boot-reps`,
      transform_mode = "linear", log_epsilon = cli_options$`log-eps`
    )
  } else NULL
  prob70_f2_fit <- if ("ggdc_prob70_f2" %in% names(merged_table) &&
                       sum(is.finite(merged_table$ggdc_prob70_f2)) >= 5L) {
    fit_single_formula_glm(
      merged_table, "d4", "ggdc_prob70_f2", cli_options$`boot-reps`,
      transform_mode = "linear", log_epsilon = cli_options$`log-eps`
    )
  } else NULL
  prob70_f3_fit <- if ("ggdc_prob70_f3" %in% names(merged_table) &&
                       sum(is.finite(merged_table$ggdc_prob70_f3)) >= 5L) {
    fit_single_formula_glm(
      merged_table, "d6", "ggdc_prob70_f3", cli_options$`boot-reps`,
      transform_mode = "linear", log_epsilon = cli_options$`log-eps`
    )
  } else NULL

  if (is.null(formula_two_fit)) {
    stop("fit mode failed: could not fit Formula 2 (d4 -> ggdc_dddh_f2).")
  }

  alt_transform <- if (cli_options$transform == "log") "linear" else "log"
  alt_formula_one <- if ("ggdc_dddh_f1" %in% names(merged_table)) {
    fit_single_formula_glm(merged_table, "d0", "ggdc_dddh_f1", 0L, alt_transform, cli_options$`log-eps`)
  } else NULL
  alt_formula_two <- if ("ggdc_dddh_f2" %in% names(merged_table)) {
    fit_single_formula_glm(merged_table, "d4", "ggdc_dddh_f2", 0L, alt_transform, cli_options$`log-eps`)
  } else NULL
  alt_formula_three <- if ("ggdc_dddh_f3" %in% names(merged_table)) {
    fit_single_formula_glm(merged_table, "d6", "ggdc_dddh_f3", 0L, alt_transform, cli_options$`log-eps`)
  } else NULL

  calibration_label <- if (!is.null(cli_options$`calibration-label`) &&
                           nzchar(trimws(cli_options$`calibration-label`))) {
    trimws(cli_options$`calibration-label`)
  } else {
    "EMPIRICAL_BENCHMARK_FIT"
  }
  aligner_provenance <- extract_aligner_provenance(cli_options$`manifest-json`)

  if (!is.null(cli_options$`emit-loocv-tsv`)) {
    loocv_table <- copy(merged_table)
    if (".pair_key" %in% names(loocv_table)) {
      loocv_table[, .pair_key := NULL]
    }
    valid_f1_oof <- !is.null(formula_one_fit) && (length(formula_one_fit$oof_predictions) == nrow(loocv_table))
    valid_f2_oof <- length(formula_two_fit$oof_predictions) == nrow(loocv_table)
    valid_f3_oof <- !is.null(formula_three_fit) && (length(formula_three_fit$oof_predictions) == nrow(loocv_table))
    f2_oof_est <- if (valid_f2_oof) formula_two_fit$oof_predictions else rep(NA_real_, nrow(loocv_table))
    f2_oof_low <- if (valid_f2_oof) formula_two_fit$oof_ci_low else rep(NA_real_, nrow(loocv_table))
    f2_oof_high <- if (valid_f2_oof) formula_two_fit$oof_ci_high else rep(NA_real_, nrow(loocv_table))
    loocv_table[, `:=`(
      dddh_f1_pct = if (valid_f1_oof) round(formula_one_fit$oof_predictions, 4) else NA_real_,
      dddh_f1_ci_low = if (valid_f1_oof) round(formula_one_fit$oof_ci_low, 4) else NA_real_,
      dddh_f1_ci_high = if (valid_f1_oof) round(formula_one_fit$oof_ci_high, 4) else NA_real_,
      prob_dddh_ge_70_f1 = if (!is.null(prob70_f1_fit) && length(prob70_f1_fit$oof_predictions) == nrow(loocv_table)) {
        round(prob70_f1_fit$oof_predictions, 4)
      } else NA_real_,
      dddh_f2_pct = round(f2_oof_est, 4),
      dddh_f2_ci_low = round(f2_oof_low, 4),
      dddh_f2_ci_high = round(f2_oof_high, 4),
      prob_dddh_ge_70_f2 = if (!is.null(prob70_f2_fit) && length(prob70_f2_fit$oof_predictions) == nrow(loocv_table)) {
        round(prob70_f2_fit$oof_predictions, 4)
      } else NA_real_,
      dddh_f3_pct = if (valid_f3_oof) round(formula_three_fit$oof_predictions, 4) else NA_real_,
      dddh_f3_ci_low = if (valid_f3_oof) round(formula_three_fit$oof_ci_low, 4) else NA_real_,
      dddh_f3_ci_high = if (valid_f3_oof) round(formula_three_fit$oof_ci_high, 4) else NA_real_,
      prob_dddh_ge_70_f3 = if (!is.null(prob70_f3_fit) && length(prob70_f3_fit$oof_predictions) == nrow(loocv_table)) {
        round(prob70_f3_fit$oof_predictions, 4)
      } else NA_real_,
      species_same_70 = ifelse(is.finite(f2_oof_est), f2_oof_est >= 70.0, NA),
      subspecies_same_79 = ifelse(is.finite(f2_oof_est), f2_oof_est >= 79.0, NA),
      borderline_70_flag = ifelse(is.finite(f2_oof_low) & is.finite(f2_oof_high), f2_oof_low < 70.0 & f2_oof_high >= 70.0, NA),
      calibration_status = paste0(calibration_label, "_LOOCV")
    )]
    dir.create(dirname(cli_options$`emit-loocv-tsv`), recursive = TRUE, showWarnings = FALSE)
    fwrite(loocv_table, cli_options$`emit-loocv-tsv`, sep = "\t", na = "NA")
  }

  model_bundle <- list(
    calibration_status = calibration_label,
    transform_mode = cli_options$transform,
    log_epsilon = cli_options$`log-eps`,
    created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    n_matched_pairs = nrow(merged_table),
    boot_reps = cli_options$`boot-reps`,
    seed = cli_options$seed,
    aligner_provenance = aligner_provenance,
    formulas = list(
      formula_one = strip_out_of_fold_vectors_for_rds(formula_one_fit),
      formula_two = strip_out_of_fold_vectors_for_rds(formula_two_fit),
      formula_three = strip_out_of_fold_vectors_for_rds(formula_three_fit)
    ),
    prob70_formulas = list(
      formula_one = strip_out_of_fold_vectors_for_rds(prob70_f1_fit),
      formula_two = strip_out_of_fold_vectors_for_rds(prob70_f2_fit),
      formula_three = strip_out_of_fold_vectors_for_rds(prob70_f3_fit)
    ),
    prob70_formula_two = strip_out_of_fold_vectors_for_rds(prob70_f2_fit)
  )

  dir.create(dirname(cli_options$`model-rds`), recursive = TRUE, showWarnings = FALSE)
  saveRDS(model_bundle, cli_options$`model-rds`)

  summarize_fit <- function(formula_item) {
    if (is.null(formula_item)) return(NULL)
    list(
      dist_col = formula_item$dist_col,
      dddh_col = formula_item$dddh_col,
      transform_mode = formula_item$transform_mode,
      n_pairs = formula_item$n_pairs,
      n_interior_train = formula_item$n_interior_train,
      coefficients = formula_item$coefficients,
      bootstrap_ci = formula_item$bootstrap_ci,
      ci_envelope = formula_item$ci_envelope,
      in_sample_mae_pct = formula_item$in_sample_mae_pct,
      in_sample_rmse_pct = formula_item$in_sample_rmse_pct,
      loo_cv_mae_pct = formula_item$loo_cv_mae_pct,
      loo_cv_rmse_pct = formula_item$loo_cv_rmse_pct,
      loo_cv_bias_pct = formula_item$loo_cv_bias_pct,
      loo_cv_loa_low_pct = formula_item$loo_cv_loa_low_pct,
      loo_cv_loa_high_pct = formula_item$loo_cv_loa_high_pct,
      loo_cv_species_70_concordance = formula_item$loo_cv_species_70_concordance,
      loo_cv_species_70_nongrey_n = formula_item$loo_cv_species_70_nongrey_n,
      loo_cv_species_70_nongrey_concordance = formula_item$loo_cv_species_70_nongrey_concordance,
      loo_cv_subspecies_79_concordance = formula_item$loo_cv_subspecies_79_concordance,
      spline_in_sample_mae_pct = formula_item$spline_in_sample_mae_pct
    )
  }

  build_transform_pair <- function(primary_fit, secondary_fit) {
    if (is.null(primary_fit) || is.null(secondary_fit)) return(NULL)
    log_fit <- if (primary_fit$transform_mode == "log") primary_fit else secondary_fit
    linear_fit <- if (primary_fit$transform_mode == "linear") primary_fit else secondary_fit
    list(
      log_in_sample_mae_pct = log_fit$in_sample_mae_pct,
      log_loo_cv_mae_pct = log_fit$loo_cv_mae_pct,
      log_loo_cv_rmse_pct = log_fit$loo_cv_rmse_pct,
      linear_in_sample_mae_pct = linear_fit$in_sample_mae_pct,
      linear_loo_cv_mae_pct = linear_fit$loo_cv_mae_pct,
      linear_loo_cv_rmse_pct = linear_fit$loo_cv_rmse_pct
    )
  }

  summary_payload <- list(
    calibration_status = model_bundle$calibration_status,
    transform_mode = model_bundle$transform_mode,
    log_epsilon = model_bundle$log_epsilon,
    created_utc = model_bundle$created_utc,
    n_matched_pairs = model_bundle$n_matched_pairs,
    aligner_provenance = aligner_provenance,
    formulas = lapply(model_bundle$formulas, summarize_fit),
    prob70_formulas = lapply(model_bundle$prob70_formulas, summarize_fit),
    prob70_formula_two = summarize_fit(model_bundle$prob70_formula_two),
    transform_comparison = list(
      formula_one = build_transform_pair(formula_one_fit, alt_formula_one),
      formula_two = build_transform_pair(formula_two_fit, alt_formula_two),
      formula_three = build_transform_pair(formula_three_fit, alt_formula_three)
    )
  )

  if (!is.null(cli_options$`out-json`)) {
    dir.create(dirname(cli_options$`out-json`), recursive = TRUE, showWarnings = FALSE)
    write_json(
      summary_payload,
      cli_options$`out-json`,
      auto_unbox = TRUE,
      null = "null",
      digits = NA,
      pretty = TRUE
    )
  }
  cat(sprintf(
    "[calibrate_dddh.R fit] Fitted %s-transform GLMs on %d pairs (f2 MAE=%.4f%%, LOO-CV MAE=%.4f%%). Saved %s\n",
    cli_options$transform,
    nrow(merged_table),
    formula_two_fit$in_sample_mae_pct,
    formula_two_fit$loo_cv_mae_pct,
    cli_options$`model-rds`
  ))
} else if (cli_options$mode == "predict") {
  if (is.null(cli_options$`model-rds`) || !file.exists(cli_options$`model-rds`)) {
    stop("predict mode requires an existing --model-rds file.")
  }
  if (is.null(cli_options$`out-tsv`)) {
    stop("predict mode requires --out-tsv.")
  }

  model_bundle <- readRDS(cli_options$`model-rds`)
  is_prefiltered_row <- grepl("^PREFILTERED_", local_pair_table$status)
  valid_d0_mask <- !is_prefiltered_row & is.finite(local_pair_table$d0)
  valid_d4_mask <- !is_prefiltered_row & is.finite(local_pair_table$d4)
  valid_d6_mask <- !is_prefiltered_row & is.finite(local_pair_table$d6)

  row_count <- nrow(local_pair_table)
  formula_one_est <- rep(NA_real_, row_count)
  formula_one_ci_low <- rep(NA_real_, row_count)
  formula_one_ci_high <- rep(NA_real_, row_count)
  if (!is.null(model_bundle$formulas$formula_one) && any(valid_d0_mask)) {
    formula_one_predictions <- predict_formula_with_confidence_interval(
      model_bundle$formulas$formula_one,
      local_pair_table$d0[valid_d0_mask]
    )
    formula_one_est[valid_d0_mask] <- formula_one_predictions$estimate
    formula_one_ci_low[valid_d0_mask] <- formula_one_predictions$ci_low
    formula_one_ci_high[valid_d0_mask] <- formula_one_predictions$ci_high
  }

  formula_two_est <- rep(NA_real_, row_count)
  formula_two_ci_low <- rep(NA_real_, row_count)
  formula_two_ci_high <- rep(NA_real_, row_count)
  if (!is.null(model_bundle$formulas$formula_two) && any(valid_d4_mask)) {
    formula_two_predictions <- predict_formula_with_confidence_interval(
      model_bundle$formulas$formula_two,
      local_pair_table$d4[valid_d4_mask]
    )
    formula_two_est[valid_d4_mask] <- formula_two_predictions$estimate
    formula_two_ci_low[valid_d4_mask] <- formula_two_predictions$ci_low
    formula_two_ci_high[valid_d4_mask] <- formula_two_predictions$ci_high
  }

  formula_three_est <- rep(NA_real_, row_count)
  formula_three_ci_low <- rep(NA_real_, row_count)
  formula_three_ci_high <- rep(NA_real_, row_count)
  if (!is.null(model_bundle$formulas$formula_three) && any(valid_d6_mask)) {
    formula_three_predictions <- predict_formula_with_confidence_interval(
      model_bundle$formulas$formula_three,
      local_pair_table$d6[valid_d6_mask]
    )
    formula_three_est[valid_d6_mask] <- formula_three_predictions$estimate
    formula_three_ci_low[valid_d6_mask] <- formula_three_predictions$ci_low
    formula_three_ci_high[valid_d6_mask] <- formula_three_predictions$ci_high
  }

  prob70_f1_model <- if (!is.null(model_bundle$prob70_formulas) && !is.null(model_bundle$prob70_formulas$formula_one)) {
    model_bundle$prob70_formulas$formula_one
  } else NULL
  prob70_f2_model <- if (!is.null(model_bundle$prob70_formulas) && !is.null(model_bundle$prob70_formulas$formula_two)) {
    model_bundle$prob70_formulas$formula_two
  } else {
    model_bundle$prob70_formula_two
  }
  prob70_f3_model <- if (!is.null(model_bundle$prob70_formulas) && !is.null(model_bundle$prob70_formulas$formula_three)) {
    model_bundle$prob70_formulas$formula_three
  } else NULL

  prob70_f1_est <- rep(NA_real_, row_count)
  if (!is.null(prob70_f1_model) && any(valid_d0_mask)) {
    prob70_f1_est[valid_d0_mask] <- predict_formula_with_confidence_interval(
      prob70_f1_model,
      local_pair_table$d0[valid_d0_mask]
    )$estimate
  }

  prob70_f2_est <- rep(NA_real_, row_count)
  if (!is.null(prob70_f2_model) && any(valid_d4_mask)) {
    prob70_f2_est[valid_d4_mask] <- predict_formula_with_confidence_interval(
      prob70_f2_model,
      local_pair_table$d4[valid_d4_mask]
    )$estimate
  }

  prob70_f3_est <- rep(NA_real_, row_count)
  if (!is.null(prob70_f3_model) && any(valid_d6_mask)) {
    prob70_f3_est[valid_d6_mask] <- predict_formula_with_confidence_interval(
      prob70_f3_model,
      local_pair_table$d6[valid_d6_mask]
    )$estimate
  }

  local_pair_table[, `:=`(
    dddh_f1_pct = round(formula_one_est, 4),
    dddh_f1_ci_low = round(formula_one_ci_low, 4),
    dddh_f1_ci_high = round(formula_one_ci_high, 4),
    prob_dddh_ge_70_f1 = round(prob70_f1_est, 4),
    dddh_f2_pct = round(formula_two_est, 4),
    dddh_f2_ci_low = round(formula_two_ci_low, 4),
    dddh_f2_ci_high = round(formula_two_ci_high, 4),
    prob_dddh_ge_70_f2 = round(prob70_f2_est, 4),
    dddh_f3_pct = round(formula_three_est, 4),
    dddh_f3_ci_low = round(formula_three_ci_low, 4),
    dddh_f3_ci_high = round(formula_three_ci_high, 4),
    prob_dddh_ge_70_f3 = round(prob70_f3_est, 4),
    species_same_70 = ifelse(is.finite(formula_two_est), formula_two_est >= 70.0, NA),
    subspecies_same_79 = ifelse(is.finite(formula_two_est), formula_two_est >= 79.0, NA),
    borderline_70_flag = ifelse(
      is.finite(formula_two_ci_low) & is.finite(formula_two_ci_high),
      (formula_two_ci_low < 70.0) & (formula_two_ci_high >= 70.0),
      NA
    ),
    delta_gc_gt1pct_flag = delta_gc > 1.0,
    low_cov_d4_unreliable_flag = grepl("LOW_COVERAGE_D4_UNRELIABLE", qc_flags, fixed = TRUE),
    skani_high_ani_low_af_flag = grepl("SKANI_HIGH_ANI_LOW_AF", qc_flags, fixed = TRUE),
    calibration_status = ifelse(
      is_prefiltered_row,
      status,
      ifelse(
        is.finite(formula_two_est),
        model_bundle$calibration_status,
        "PREFILTERED_NA"
      )
    )
  )]

  dir.create(dirname(cli_options$`out-tsv`), recursive = TRUE, showWarnings = FALSE)
  fwrite(local_pair_table, cli_options$`out-tsv`, sep = "\t", na = "NA")
  cat(sprintf(
    "[calibrate_dddh.R predict] Wrote %d calibrated rows to %s (status=%s)\n",
    nrow(local_pair_table), cli_options$`out-tsv`, model_bundle$calibration_status
  ))
} else {
  stop(sprintf("Unknown --mode '%s'. Expected stub-check | fit | predict.", cli_options$mode))
}
