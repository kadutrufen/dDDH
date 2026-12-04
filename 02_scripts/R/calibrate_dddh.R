#!/usr/bin/env Rscript
# calibrate_dddh.R — Statistical GLM calibration from GBDP distances (d0, d4, d6) to dDDH% & 95% CIs.
#
# TODO_VERIFY_FROM_LITERATURE:
#   Meier-Kolthoff et al. (2013, BMC Bioinformatics 14:60; Additional file 1 CSV)
#   used empirical wet-lab DDH benchmark datasets to train spline / binomial GLM
#   models rather than publishing universal static GGDC 2.1/3.0 server weights,
#   and GGDC 3.0 (Meier-Kolthoff et al. 2022, Nucl Acids Res 50:W210-W215) does
#   not publish server formula coefficients verbatim. Therefore no unverified GLM
#   coefficients are hardcoded here; retrieve/verify against Additional file 1 or
#   fit empirically via `--mode fit` on your GGDC 3.0 benchmark in 01_data/ggdc_benchmark/.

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
  make_option("--model-rds", type = "character", default = NULL,
              help = "Path to calibration .rds model (output in fit mode, input in predict mode)"),
  make_option("--out-tsv", type = "character", default = NULL,
              help = "Output TSV path (stub-check / predict mode)"),
  make_option("--out-json", type = "character", default = NULL,
              help = "Calibration fit summary JSON path (fit mode)"),
  make_option("--boot-reps", type = "integer", default = 200L,
              help = "Bootstrap replicates for empirical calibration diagnostics [default: %default]"),
  make_option("--seed", type = "integer", default = 20261204L,
              help = "RNG seed for reproducible bootstrap [default: %default]")
)

cli_options <- parse_args(OptionParser(option_list = option_list))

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

fit_single_formula_glm <- function(merged_table, distance_column, dddh_column, bootstrap_replicates = 200L) {
  valid_rows <- merged_table[!is.na(get(distance_column)) & !is.na(get(dddh_column))]
  if (nrow(valid_rows) < 5L) {
    return(NULL)
  }
  predictor_distance <- as.numeric(valid_rows[[distance_column]])
  response_proportion <- pmin(pmax(as.numeric(valid_rows[[dddh_column]]) / 100.0, 1e-6), 1.0 - 1e-6)
  modeling_frame <- data.frame(
    predictor_distance = predictor_distance,
    response_proportion = response_proportion
  )

  glm_logit_model <- suppressWarnings(
    glm(
      response_proportion ~ predictor_distance,
      family = quasibinomial(link = "logit"),
      data = modeling_frame
    )
  )
  spline_logit_model <- tryCatch(
    suppressWarnings(
      glm(
        response_proportion ~ splines::ns(
          predictor_distance,
          df = min(3L, max(1L, length(unique(predictor_distance)) - 2L))
        ),
        family = quasibinomial(link = "logit"),
        data = modeling_frame
      )
    ),
    error = function(fit_error) NULL
  )

  predicted_percent <- as.numeric(
    predict(glm_logit_model, newdata = modeling_frame, type = "response")
  ) * 100.0
  observed_percent <- as.numeric(valid_rows[[dddh_column]])
  prediction_errors <- predicted_percent - observed_percent

  bootstrap_coefficients <- matrix(NA_real_, nrow = bootstrap_replicates, ncol = 2L)
  pair_count <- nrow(modeling_frame)
  for (bootstrap_index in seq_len(bootstrap_replicates)) {
    sampled_indices <- sample.int(pair_count, pair_count, replace = TRUE)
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
    n_pairs = pair_count,
    glm_model = glm_logit_model,
    spline_model = spline_logit_model,
    coefficients = as.list(coef(glm_logit_model)),
    bootstrap_ci = coefficient_ci,
    in_sample_mae_pct = mean(abs(prediction_errors)),
    in_sample_rmse_pct = sqrt(mean(prediction_errors^2)),
    spline_in_sample_mae_pct = if (!is.null(spline_logit_model)) {
      mean(abs(as.numeric(
        predict(spline_logit_model, newdata = modeling_frame, type = "response")
      ) * 100.0 - observed_percent))
    } else NA_real_
  )
}

predict_formula_with_ci <- function(fitted_formula, distance_vector) {
  prediction_frame <- data.frame(predictor_distance = as.numeric(distance_vector))
  link_predictions <- predict(
    fitted_formula$glm_model,
    newdata = prediction_frame,
    type = "link",
    se.fit = TRUE
  )
  estimate_pct <- plogis(link_predictions$fit) * 100.0
  ci_low_pct <- plogis(link_predictions$fit - 1.96 * link_predictions$se.fit) * 100.0
  ci_high_pct <- plogis(link_predictions$fit + 1.96 * link_predictions$se.fit) * 100.0
  list(estimate = estimate_pct, ci_low = ci_low_pct, ci_high = ci_high_pct)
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
    dddh_f2_pct = NA_real_,
    dddh_f2_ci_low = NA_real_,
    dddh_f2_ci_high = NA_real_,
    dddh_f3_pct = NA_real_,
    species_same_70 = NA,
    subspecies_same_79 = NA,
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
    query_col_name <- if ("query_fasta" %in% names(benchmark_table)) "query_fasta" else "query_label"
    ref_col_name <- if ("ref_fasta" %in% names(benchmark_table)) "ref_fasta" else "ref_label"
    benchmark_table[, .pair_key := build_canonical_pair_key(get(query_col_name), get(ref_col_name))]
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
    fit_single_formula_glm(merged_table, "d0", "ggdc_dddh_f1", cli_options$`boot-reps`)
  } else NULL
  formula_two_fit <- if ("ggdc_dddh_f2" %in% names(merged_table)) {
    fit_single_formula_glm(merged_table, "d4", "ggdc_dddh_f2", cli_options$`boot-reps`)
  } else NULL
  formula_three_fit <- if ("ggdc_dddh_f3" %in% names(merged_table)) {
    fit_single_formula_glm(merged_table, "d6", "ggdc_dddh_f3", cli_options$`boot-reps`)
  } else NULL

  if (is.null(formula_two_fit)) {
    stop("fit mode failed: could not fit Formula 2 (d4 -> ggdc_dddh_f2).")
  }

  model_bundle <- list(
    calibration_status = "EMPIRICAL_BENCHMARK_FIT",
    created_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    n_matched_pairs = nrow(merged_table),
    boot_reps = cli_options$`boot-reps`,
    seed = cli_options$seed,
    formulas = list(
      formula_one = formula_one_fit,
      formula_two = formula_two_fit,
      formula_three = formula_three_fit
    )
  )

  dir.create(dirname(cli_options$`model-rds`), recursive = TRUE, showWarnings = FALSE)
  saveRDS(model_bundle, cli_options$`model-rds`)

  summary_payload <- list(
    calibration_status = model_bundle$calibration_status,
    created_utc = model_bundle$created_utc,
    n_matched_pairs = model_bundle$n_matched_pairs,
    formulas = lapply(model_bundle$formulas, function(formula_item) {
      if (is.null(formula_item)) return(NULL)
      list(
        dist_col = formula_item$dist_col,
        dddh_col = formula_item$dddh_col,
        n_pairs = formula_item$n_pairs,
        coefficients = formula_item$coefficients,
        bootstrap_ci = formula_item$bootstrap_ci,
        in_sample_mae_pct = formula_item$in_sample_mae_pct,
        in_sample_rmse_pct = formula_item$in_sample_rmse_pct,
        spline_in_sample_mae_pct = formula_item$spline_in_sample_mae_pct
      )
    })
  )

  if (!is.null(cli_options$`out-json`)) {
    dir.create(dirname(cli_options$`out-json`), recursive = TRUE, showWarnings = FALSE)
    write_json(summary_payload, cli_options$`out-json`, auto_unbox = TRUE, pretty = TRUE)
  }
  cat(sprintf(
    "[calibrate_dddh.R fit] Fitted empirical quasibinomial GLMs on %d pairs (f2 MAE=%.3f%%). Saved %s\n",
    nrow(merged_table), formula_two_fit$in_sample_mae_pct, cli_options$`model-rds`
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

  formula_one_est <- rep(NA_real_, nrow(local_pair_table))
  if (!is.null(model_bundle$formulas$formula_one) && any(valid_d0_mask)) {
    formula_one_est[valid_d0_mask] <- predict_formula_with_ci(
      model_bundle$formulas$formula_one,
      local_pair_table$d0[valid_d0_mask]
    )$estimate
  }

  formula_two_est <- rep(NA_real_, nrow(local_pair_table))
  formula_two_ci_low <- rep(NA_real_, nrow(local_pair_table))
  formula_two_ci_high <- rep(NA_real_, nrow(local_pair_table))
  if (any(valid_d4_mask)) {
    formula_two_pred <- predict_formula_with_ci(
      model_bundle$formulas$formula_two,
      local_pair_table$d4[valid_d4_mask]
    )
    formula_two_est[valid_d4_mask] <- formula_two_pred$estimate
    formula_two_ci_low[valid_d4_mask] <- formula_two_pred$ci_low
    formula_two_ci_high[valid_d4_mask] <- formula_two_pred$ci_high
  }

  formula_three_est <- rep(NA_real_, nrow(local_pair_table))
  if (!is.null(model_bundle$formulas$formula_three) && any(valid_d6_mask)) {
    formula_three_est[valid_d6_mask] <- predict_formula_with_ci(
      model_bundle$formulas$formula_three,
      local_pair_table$d6[valid_d6_mask]
    )$estimate
  }

  local_pair_table[, `:=`(
    dddh_f1_pct = round(formula_one_est, 4),
    dddh_f2_pct = round(formula_two_est, 4),
    dddh_f2_ci_low = round(formula_two_ci_low, 4),
    dddh_f2_ci_high = round(formula_two_ci_high, 4),
    dddh_f3_pct = round(formula_three_est, 4),
    species_same_70 = ifelse(is.finite(formula_two_est), formula_two_est >= 70.0, NA),
    subspecies_same_79 = ifelse(is.finite(formula_two_est), formula_two_est >= 79.0, NA),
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
