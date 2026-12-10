#!/usr/bin/env Rscript
# plot_ggdc_validation.R — Publication 3-panel Figure 1 summarizing GGDC 3.0 calibration
# parity (Formula 2 dDDH% + Model C.I.s), Bland-Altman residuals vs. DEC-007 envelope,
# and speed-vs-accuracy Pareto frontier (n = 56), with optional external holdout overlay.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
})

option_spec_list <- list(
  make_option("--train-local-tsv", type = "character",
              default = "04_results/ggdc_n56_validation/w38_btop_query_only_aln_len_dust_no_calibrated.tsv",
              help = "Calibrated local predictions TSV for training/calibration cohort [default: %default]"),
  make_option("--train-bench-tsv", type = "character",
              default = "01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv",
              help = "Filled official GGDC 3.0 benchmark TSV [default: %default]"),
  make_option("--leaderboard-tsv", type = "character",
              default = "04_results/ggdc_n56_validation/sweep_eval/profile_leaderboard.tsv",
              help = "Stage A/B profile leaderboard TSV for Pareto frontier [default: %default]"),
  make_option("--holdout-pairs-tsv", type = "character", default = NULL,
              help = "Optional holdout_pair_comparison.tsv emitted by evaluate_external_holdout.R"),
  make_option("--out-pdf", type = "character",
              default = "04_results/ggdc_n56_validation/ggdc_validation_figure.pdf",
              help = "Output vector PDF path [default: %default]"),
  make_option("--out-png", type = "character",
              default = "04_results/ggdc_n56_validation/ggdc_validation_figure.png",
              help = "Output 300-dpi PNG path [default: %default]")
)
cli_options <- parse_args(OptionParser(option_list = option_spec_list))

strip_fasta_extension <- function(path_values) {
  base_tokens <- basename(trimws(as.character(path_values)))
  sub("\\.(fa|fna|fasta|fas)(\\.gz)?$", "", base_tokens, ignore.case = TRUE)
}

build_canonical_pair_key <- function(left_values, right_values) {
  left_clean <- strip_fasta_extension(left_values)
  right_clean <- strip_fasta_extension(right_values)
  ifelse(
    left_clean <= right_clean,
    paste0(left_clean, "||", right_clean),
    paste0(right_clean, "||", left_clean)
  )
}

compute_panel_statistics <- function(observed_values, predicted_values) {
  valid_mask <- is.finite(observed_values) & is.finite(predicted_values)
  observed_clean <- observed_values[valid_mask]
  predicted_clean <- predicted_values[valid_mask]
  difference_values <- predicted_clean - observed_clean
  pair_total <- length(observed_clean)
  mean_bias <- mean(difference_values)
  difference_std_dev <- if (pair_total >= 2L) stats::sd(difference_values) else 0.0
  pearson_r <- if (pair_total >= 2L) suppressWarnings(stats::cor(observed_clean, predicted_clean, method = "pearson")) else NA_real_
  agree_70 <- sum((observed_clean >= 70.0) == (predicted_clean >= 70.0))
  agree_79 <- sum((observed_clean >= 79.0) == (predicted_clean >= 79.0))
  list(
    pair_total = pair_total,
    pearson_r = pearson_r,
    mae = mean(abs(difference_values)),
    rmse = sqrt(mean(difference_values^2)),
    max_abs = max(abs(difference_values)),
    mean_bias = mean_bias,
    loa_low = mean_bias - 1.96 * difference_std_dev,
    loa_high = mean_bias + 1.96 * difference_std_dev,
    agree_70 = agree_70,
    agree_79 = agree_79
  )
}

if (!file.exists(cli_options$`train-local-tsv`)) {
  stop("Missing --train-local-tsv: ", cli_options$`train-local-tsv`)
}
if (!file.exists(cli_options$`train-bench-tsv`)) {
  stop("Missing --train-bench-tsv: ", cli_options$`train-bench-tsv`)
}
if (!file.exists(cli_options$`leaderboard-tsv`)) {
  stop("Missing --leaderboard-tsv: ", cli_options$`leaderboard-tsv`)
}

train_local_table <- fread(cli_options$`train-local-tsv`)
train_benchmark_table <- fread(cli_options$`train-bench-tsv`)
leaderboard_table <- fread(cli_options$`leaderboard-tsv`)

local_column_first <- if ("query_label" %in% names(train_local_table)) "query_label" else if ("fasta_a" %in% names(train_local_table)) "fasta_a" else "query_fasta"
local_column_second <- if ("ref_label" %in% names(train_local_table)) "ref_label" else if ("fasta_b" %in% names(train_local_table)) "fasta_b" else "ref_fasta"
benchmark_column_first <- if ("query_fasta" %in% names(train_benchmark_table)) "query_fasta" else "fasta_a"
benchmark_column_second <- if ("ref_fasta" %in% names(train_benchmark_table)) "ref_fasta" else "fasta_b"

train_local_table[, pair_key := build_canonical_pair_key(.SD[[1L]], .SD[[2L]]), .SDcols = c(local_column_first, local_column_second)]
train_benchmark_table[, pair_key := build_canonical_pair_key(.SD[[1L]], .SD[[2L]]), .SDcols = c(benchmark_column_first, benchmark_column_second)]
train_local_unique <- train_local_table[!duplicated(pair_key)]

train_merged <- merge(train_benchmark_table, train_local_unique, by = "pair_key", all = FALSE, suffixes = c("_bench", "_local"))
train_merged <- train_merged[is.finite(ggdc_dddh_f2) & is.finite(dddh_f2_pct)]
if (nrow(train_merged) < 2L) {
  stop("Expected at least 2 matched finite calibration pairs between --train-local-tsv and --train-bench-tsv.")
}

train_label_text <- sprintf("Calibration panel (n = %d)", nrow(train_merged))
train_plot_table <- train_merged[, .(
  ggdc_f2 = as.numeric(ggdc_dddh_f2),
  local_f2 = as.numeric(dddh_f2_pct),
  local_ci_low = if ("dddh_f2_ci_low" %in% names(train_merged)) as.numeric(dddh_f2_ci_low) else as.numeric(dddh_f2_pct),
  local_ci_high = if ("dddh_f2_ci_high" %in% names(train_merged)) as.numeric(dddh_f2_ci_high) else as.numeric(dddh_f2_pct),
  cohort_group = train_label_text
)]
train_plot_table[, residual_f2 := local_f2 - ggdc_f2]
train_statistics <- compute_panel_statistics(train_plot_table$ggdc_f2, train_plot_table$local_f2)

has_holdout <- !is.null(cli_options$`holdout-pairs-tsv`) && nzchar(cli_options$`holdout-pairs-tsv`)
holdout_plot_table <- NULL
holdout_statistics <- NULL
holdout_label_text <- NULL

if (has_holdout) {
  if (!file.exists(cli_options$`holdout-pairs-tsv`)) {
    stop("Missing --holdout-pairs-tsv: ", cli_options$`holdout-pairs-tsv`)
  }
  holdout_raw_table <- fread(cli_options$`holdout-pairs-tsv`)
  holdout_raw_table <- holdout_raw_table[is.finite(ggdc_dddh_f2) & is.finite(dddh_f2_pct)]
  if (nrow(holdout_raw_table) == 0L) {
    stop("--holdout-pairs-tsv contains zero finite matched GGDC/local Formula 2 rows.")
  }
  holdout_label_text <- sprintf("External holdout (n = %d)", nrow(holdout_raw_table))
  holdout_plot_table <- holdout_raw_table[, .(
    ggdc_f2 = as.numeric(ggdc_dddh_f2),
    local_f2 = as.numeric(dddh_f2_pct),
    local_ci_low = if ("dddh_f2_ci_low" %in% names(holdout_raw_table)) as.numeric(dddh_f2_ci_low) else as.numeric(dddh_f2_pct),
    local_ci_high = if ("dddh_f2_ci_high" %in% names(holdout_raw_table)) as.numeric(dddh_f2_ci_high) else as.numeric(dddh_f2_pct),
    cohort_group = holdout_label_text
  )]
  holdout_plot_table[, residual_f2 := local_f2 - ggdc_f2]
  holdout_statistics <- compute_panel_statistics(holdout_plot_table$ggdc_f2, holdout_plot_table$local_f2)
  combined_plot_table <- rbindlist(list(train_plot_table, holdout_plot_table))
  cohort_levels <- c(train_label_text, holdout_label_text)
  cohort_colors <- setNames(c("#0072B2", "#D55E00"), cohort_levels)
  cohort_shapes <- setNames(c(16, 18), cohort_levels)
  cohort_sizes <- setNames(c(2.15, 2.75), cohort_levels)
} else {
  combined_plot_table <- copy(train_plot_table)
  cohort_levels <- c(train_label_text)
  cohort_colors <- setNames(c("#0072B2"), cohort_levels)
  cohort_shapes <- setNames(c(16), cohort_levels)
  cohort_sizes <- setNames(c(2.2), cohort_levels)
}
combined_plot_table[, cohort_factor := factor(cohort_group, levels = cohort_levels)]

panel_base_theme <- theme_bw(base_size = 10.2) +
  theme(
    panel.background = element_rect(fill = "white", color = "#333333", linewidth = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    axis.title = element_text(face = "bold", size = 9.6, color = "#1A1A1A"),
    axis.text = element_text(size = 8.5, color = "#222222"),
    plot.title = element_text(face = "bold", size = 11.0, hjust = 0, color = "#111111"),
    plot.subtitle = element_text(size = 8.2, hjust = 0, color = "#444444"),
    plot.margin = margin(t = 6, r = 10, b = 6, l = 8),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 7.9),
    legend.key.size = unit(0.85, "lines"),
    legend.margin = margin(t = 2, b = 0)
  )

# --- Panel A: Formula 2 dDDH% Parity + Model C.I.s ---
parity_min_raw <- min(combined_plot_table$ggdc_f2, combined_plot_table$local_ci_low, na.rm = TRUE)
parity_lower <- max(0.0, floor((parity_min_raw - 5.0) / 10.0) * 10.0)
if (parity_lower > 55.0) {
  parity_lower <- 50.0
}
parity_upper <- 102.5

parity_annotation_lines <- c(
  sprintf("Calib. (n = %d): r = %.6f", train_statistics$pair_total, train_statistics$pearson_r),
  sprintf("  MAE = %.3f pp | RMSE = %.3f pp", train_statistics$mae, train_statistics$rmse),
  sprintf("  70%%: %d/%d (%.1f%%) | 79%%: %d/%d (%.1f%%)",
          train_statistics$agree_70, train_statistics$pair_total, 100.0 * train_statistics$agree_70 / train_statistics$pair_total,
          train_statistics$agree_79, train_statistics$pair_total, 100.0 * train_statistics$agree_79 / train_statistics$pair_total)
)
if (has_holdout) {
  holdout_pearson_label <- if (is.finite(holdout_statistics$pearson_r)) sprintf("%.6f", holdout_statistics$pearson_r) else "NA"
  parity_annotation_lines <- c(
    parity_annotation_lines,
    sprintf("Holdout (n = %d): r = %s | MAE = %.3f pp", holdout_statistics$pair_total, holdout_pearson_label, holdout_statistics$mae),
    sprintf("  70%%: %d/%d (%.1f%%) | 79%%: %d/%d (%.1f%%)",
            holdout_statistics$agree_70, holdout_statistics$pair_total, 100.0 * holdout_statistics$agree_70 / holdout_statistics$pair_total,
            holdout_statistics$agree_79, holdout_statistics$pair_total, 100.0 * holdout_statistics$agree_79 / holdout_statistics$pair_total)
  )
}
parity_annotation_text <- paste(parity_annotation_lines, collapse = "\n")

panel_a <- ggplot(combined_plot_table, aes(x = ggdc_f2, y = local_f2)) +
  geom_vline(xintercept = 70.0, linetype = "dashed", color = "#009E73", linewidth = 0.55) +
  geom_hline(yintercept = 70.0, linetype = "dashed", color = "#009E73", linewidth = 0.55) +
  geom_vline(xintercept = 79.0, linetype = "dashed", color = "#CC79A7", linewidth = 0.55) +
  geom_hline(yintercept = 79.0, linetype = "dashed", color = "#CC79A7", linewidth = 0.55) +
  geom_abline(slope = 1.0, intercept = 0.0, color = "#4D4D4D", linewidth = 0.65) +
  geom_errorbar(
    aes(ymin = local_ci_low, ymax = local_ci_high, color = cohort_factor),
    width = 0,
    linewidth = 0.42,
    alpha = 0.55
  ) +
  geom_point(
    aes(color = cohort_factor, shape = cohort_factor, size = cohort_factor),
    alpha = 0.90
  ) +
  annotate(
    "label",
    x = parity_lower + 1.5,
    y = parity_upper - 1.0,
    label = parity_annotation_text,
    hjust = 0,
    vjust = 1,
    size = 2.55,
    color = "#1A1A1A",
    fill = alpha("white", 0.92),
    label.padding = unit(0.32, "lines"),
    linewidth = 0.3
  ) +
  annotate(
    "text",
    x = 69.0,
    y = parity_lower + 1.4,
    label = "70%\nspecies",
    hjust = 1,
    vjust = 0,
    size = 2.25,
    fontface = "bold",
    color = "#007A59",
    lineheight = 0.92
  ) +
  annotate(
    "text",
    x = 80.0,
    y = parity_lower + 1.4,
    label = "79%\nsubsp.",
    hjust = 0,
    vjust = 0,
    size = 2.25,
    fontface = "bold",
    color = "#9E4F7C",
    lineheight = 0.92
  ) +
  scale_x_continuous(limits = c(parity_lower, parity_upper), breaks = seq(0, 100, by = 10), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(parity_lower, parity_upper), breaks = seq(0, 100, by = 10), expand = c(0.01, 0.01)) +
  scale_color_manual(values = cohort_colors, name = NULL) +
  scale_shape_manual(values = cohort_shapes, name = NULL) +
  scale_size_manual(values = cohort_sizes, name = NULL) +
  labs(
    title = "A   Formula 2 dDDH Parity & Model C.I.s",
    subtitle = "Vertical bars show quadratic logit-variance Model C.I. envelope",
    x = "Official GGDC 3.0 Formula 2 dDDH (%)",
    y = "Local dddh (--preset ggdc3) dDDH (%)"
  ) +
  panel_base_theme +
  guides(color = guide_legend(nrow = 1L, override.aes = list(size = 2.6, linewidth = 0.5)))

# --- Panel B: Bland-Altman Residuals vs. DEC-007 Envelope ---
max_abs_residual <- max(abs(combined_plot_table$residual_f2), abs(train_statistics$loa_low), abs(train_statistics$loa_high), na.rm = TRUE)
residual_y_limit <- max(3.05, ceiling((max_abs_residual * 1.32) * 2.0) / 2.0)

snap_near_zero_to_zero <- function(numeric_value, tolerance_threshold = 0.0005) {
  ifelse(is.finite(numeric_value) & abs(numeric_value) < tolerance_threshold, 0.0, numeric_value)
}

bland_altman_annotation_lines <- c(
  sprintf("Calib. bias = %+.3f pp", snap_near_zero_to_zero(train_statistics$mean_bias)),
  sprintf("95%% LoA = [%+.3f, %+.3f] pp", snap_near_zero_to_zero(train_statistics$loa_low), snap_near_zero_to_zero(train_statistics$loa_high)),
  sprintf("Max |err| = %.3f pp", train_statistics$max_abs)
)
if (has_holdout) {
  bland_altman_annotation_lines <- c(
    bland_altman_annotation_lines,
    sprintf("Holdout bias = %+.3f pp (LoA [%+.2f, %+.2f] pp)",
            snap_near_zero_to_zero(holdout_statistics$mean_bias), snap_near_zero_to_zero(holdout_statistics$loa_low, 0.005), snap_near_zero_to_zero(holdout_statistics$loa_high, 0.005))
  )
}
bland_altman_annotation_text <- paste(bland_altman_annotation_lines, collapse = "\n")

panel_b <- ggplot(combined_plot_table, aes(x = ggdc_f2, y = residual_f2)) +
  annotate(
    "rect",
    xmin = parity_lower,
    xmax = parity_upper,
    ymin = -2.5,
    ymax = 2.5,
    fill = "#009E73",
    alpha = 0.09
  ) +
  geom_hline(yintercept = c(-2.5, 2.5), linetype = "dotted", color = "#007A59", linewidth = 0.60) +
  geom_hline(yintercept = 0.0, linetype = "solid", color = "#8C8C8C", linewidth = 0.40) +
  geom_vline(xintercept = 70.0, linetype = "dashed", color = "#BDBDBD", linewidth = 0.45) +
  geom_hline(yintercept = train_statistics$mean_bias, color = "#0072B2", linewidth = 0.65) +
  geom_hline(yintercept = c(train_statistics$loa_low, train_statistics$loa_high), linetype = "dashed", color = "#0072B2", linewidth = 0.55) +
  geom_point(
    aes(color = cohort_factor, shape = cohort_factor, size = cohort_factor),
    alpha = 0.90
  ) +
  annotate(
    "label",
    x = parity_lower + 1.5,
    y = residual_y_limit * 0.95,
    label = bland_altman_annotation_text,
    hjust = 0,
    vjust = 1,
    size = 2.55,
    color = "#1A1A1A",
    fill = alpha("white", 0.92),
    label.padding = unit(0.32, "lines"),
    linewidth = 0.3
  ) +
  annotate(
    "text",
    x = parity_upper - 1.5,
    y = 2.58,
    label = "DEC-007 gate: +2.5 pp",
    hjust = 1,
    vjust = 0,
    size = 2.30,
    fontface = "italic",
    color = "#007A59"
  ) +
  annotate(
    "text",
    x = parity_upper - 1.5,
    y = -2.58,
    label = "DEC-007 gate: -2.5 pp",
    hjust = 1,
    vjust = 1,
    size = 2.30,
    fontface = "italic",
    color = "#007A59"
  ) +
  annotate(
    "text",
    x = 70.9,
    y = -residual_y_limit * 0.94,
    label = "70% cutoff",
    hjust = 0,
    vjust = 0,
    size = 2.25,
    color = "#666666"
  ) +
  scale_x_continuous(limits = c(parity_lower, parity_upper), breaks = seq(0, 100, by = 10), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(-residual_y_limit, residual_y_limit), expand = c(0.01, 0.01)) +
  scale_color_manual(values = cohort_colors, name = NULL) +
  scale_shape_manual(values = cohort_shapes, name = NULL) +
  scale_size_manual(values = cohort_sizes, name = NULL) +
  labs(
    title = "B   Bland-Altman Residuals (Formula 2)",
    subtitle = "Solid/dashed blue: mean bias & 95% LoA; green band: +/-2.5 pp gate",
    x = "Official GGDC 3.0 Formula 2 dDDH (%)",
    y = "Residual: Local - GGDC 3.0 (pp)"
  ) +
  panel_base_theme +
  guides(color = guide_legend(nrow = 1L, override.aes = list(size = 2.6)))

# --- Panel C: Speed vs. Accuracy Pareto Frontier (n = 56) ---
pareto_table <- copy(leaderboard_table)
pareto_table[, wall_sec := pmax(as.numeric(wall_clock_ms) / 1000.0, 1e-3)]
pareto_table[, mae_plot := pmax(as.numeric(d4_mae), 1e-6)]

if (!("is_pareto_optimal_d4" %in% names(pareto_table))) {
  pareto_flags <- logical(nrow(pareto_table))
  for (row_index in seq_len(nrow(pareto_table))) {
    dominated_mask <- (pareto_table$wall_sec <= pareto_table$wall_sec[row_index]) &
      (pareto_table$mae_plot <= pareto_table$mae_plot[row_index]) &
      ((pareto_table$wall_sec < pareto_table$wall_sec[row_index]) | (pareto_table$mae_plot < pareto_table$mae_plot[row_index]))
    pareto_flags[row_index] <- !any(dominated_mask)
  }
  pareto_table[, is_pareto_optimal_d4 := pareto_flags]
} else {
  pareto_table[, is_pareto_optimal_d4 := as.logical(is_pareto_optimal_d4)]
}

short_label_map <- c(
  w38_btop_query_only_aln_len_dust_no = "w38 query-only\naln_len (default)",
  w38_btop_exact_aln_len_dust_soft = "w38 exact\naln_len (soft)",
  w38_btop_exact_aln_len_dust_no = "w38 exact\naln_len (no DUST)",
  w46_btop_exact_aln_len_dust_no = "w46 exact\naln_len",
  w28_btop_exact_aln_len_dust_no = "w28 exact\naln_len",
  w38_btop_query_only_mean_dust_soft = "w38 query-only\nmean (soft)",
  w38_btop_exact_mean_dust_no = "w38 exact\nmean (no DUST)",
  engine_nucmer = "nucmer\n(MUMmer4)"
)

pareto_table[, display_name := ifelse(
  profile_name %in% names(short_label_map),
  short_label_map[profile_name],
  gsub("_", " ", profile_name)
)]

pareto_table[, tier_label := ifelse(
  profile_name == "w38_btop_query_only_aln_len_dust_no",
  "Default (--preset ggdc3)",
  ifelse(is_pareto_optimal_d4, "Pareto-optimal", "Dominated")
)]
tier_levels <- c("Default (--preset ggdc3)", "Pareto-optimal", "Dominated")
present_tiers <- tier_levels[tier_levels %in% pareto_table$tier_label]
pareto_table[, tier_factor := factor(tier_label, levels = present_tiers)]

tier_colors <- c(
  "Default (--preset ggdc3)" = "#D55E00",
  "Pareto-optimal" = "#0072B2",
  "Dominated" = "#6E6E6E"
)[present_tiers]
tier_shapes <- c(
  "Default (--preset ggdc3)" = 18,
  "Pareto-optimal" = 16,
  "Dominated" = 17
)[present_tiers]
tier_sizes <- c(
  "Default (--preset ggdc3)" = 4.0,
  "Pareto-optimal" = 2.9,
  "Dominated" = 2.6
)[present_tiers]

# Deterministic label placement multipliers for the 8 n=56 benchmark profiles (generic fallback otherwise)
x_label_multiplier_map <- c(
  w38_btop_query_only_aln_len_dust_no = 1.07,
  w38_btop_exact_aln_len_dust_soft = 1.08,
  w38_btop_exact_aln_len_dust_no = 0.93,
  w46_btop_exact_aln_len_dust_no = 0.93,
  w28_btop_exact_aln_len_dust_no = 1.06,
  w38_btop_query_only_mean_dust_soft = 1.07,
  w38_btop_exact_mean_dust_no = 0.93,
  engine_nucmer = 0.94
)
y_label_multiplier_map <- c(
  w38_btop_query_only_aln_len_dust_no = 0.92,
  w38_btop_exact_aln_len_dust_soft = 1.24,
  w38_btop_exact_aln_len_dust_no = 0.78,
  w46_btop_exact_aln_len_dust_no = 1.12,
  w28_btop_exact_aln_len_dust_no = 1.00,
  w38_btop_query_only_mean_dust_soft = 0.92,
  w38_btop_exact_mean_dust_no = 1.28,
  engine_nucmer = 0.72
)
label_hjust_map <- c(
  w38_btop_query_only_aln_len_dust_no = 0.0,
  w38_btop_exact_aln_len_dust_soft = 0.0,
  w38_btop_exact_aln_len_dust_no = 1.0,
  w46_btop_exact_aln_len_dust_no = 1.0,
  w28_btop_exact_aln_len_dust_no = 0.0,
  w38_btop_query_only_mean_dust_soft = 0.0,
  w38_btop_exact_mean_dust_no = 1.0,
  engine_nucmer = 1.0
)

pareto_table[, label_x := wall_sec * ifelse(profile_name %in% names(x_label_multiplier_map), x_label_multiplier_map[profile_name], 1.0)]
pareto_table[, label_y := mae_plot * ifelse(profile_name %in% names(y_label_multiplier_map), y_label_multiplier_map[profile_name], 1.22)]
pareto_table[, label_hjust := ifelse(profile_name %in% names(label_hjust_map), label_hjust_map[profile_name], 0.5)]

frontier_line_table <- pareto_table[is_pareto_optimal_d4 == TRUE]
setorder(frontier_line_table, wall_sec, mae_plot)

wall_min_plot <- min(pareto_table$wall_sec, pareto_table$label_x) * 0.56
wall_max_plot <- max(pareto_table$wall_sec, pareto_table$label_x) * 1.25
mae_min_plot <- min(pareto_table$mae_plot, 0.002) * 0.52
mae_max_plot <- max(pareto_table$mae_plot, 0.002) * 1.75

panel_c <- ggplot(pareto_table, aes(x = wall_sec, y = mae_plot)) +
  geom_hline(yintercept = 0.002, linetype = "dashed", color = "#007A59", linewidth = 0.62) +
  annotate(
    "text",
    x = wall_max_plot * 0.96,
    y = 0.002 * 1.12,
    label = "DEC-007 gate: d4 MAE <= 0.002",
    hjust = 1,
    vjust = 0,
    size = 2.30,
    fontface = "italic",
    color = "#007A59"
  )

if (nrow(frontier_line_table) >= 2L) {
  panel_c <- panel_c +
    geom_line(
      data = frontier_line_table,
      aes(x = wall_sec, y = mae_plot),
      inherit.aes = FALSE,
      color = "#0072B2",
      linewidth = 0.80,
      linetype = "solid",
      alpha = 0.85
    )
}

panel_c <- panel_c +
  geom_segment(
    aes(xend = label_x, yend = label_y),
    color = "#BDBDBD",
    linewidth = 0.30,
    alpha = 0.8
  ) +
  geom_point(
    aes(color = tier_factor, shape = tier_factor, size = tier_factor),
    alpha = 0.95
  ) +
  geom_text(
    aes(x = label_x, y = label_y, label = display_name, hjust = label_hjust,
        color = tier_factor, fontface = ifelse(profile_name == "w38_btop_query_only_aln_len_dust_no", "bold", "plain")),
    size = 2.25,
    lineheight = 0.90,
    show.legend = FALSE
  ) +
  scale_x_log10(
    limits = c(wall_min_plot, wall_max_plot),
    labels = label_number(drop0trailing = TRUE)
  ) +
  scale_y_log10(
    limits = c(mae_min_plot, mae_max_plot),
    labels = label_number(accuracy = 0.0001, drop0trailing = TRUE)
  ) +
  scale_color_manual(values = tier_colors, name = NULL) +
  scale_shape_manual(values = tier_shapes, name = NULL) +
  scale_size_manual(values = tier_sizes, name = NULL) +
  labs(
    title = sprintf("C   Speed vs. Accuracy Pareto (%d profiles)", nrow(pareto_table)),
    subtitle = "Wall time (--jobs 18) vs. GGDC 3.0 Formula 2 d4 MAE (log-log)",
    x = "Wall-Clock Time (s)",
    y = "Formula 2 d4 MAE vs. GGDC 3.0"
  ) +
  panel_base_theme +
  guides(color = guide_legend(nrow = 1L, override.aes = list(size = 2.7)))

main_title_text <- if (has_holdout) {
  sprintf("GGDC 3.0 Empirical Validation (Calibration n = %d + External Holdout n = %d)",
          train_statistics$pair_total, holdout_statistics$pair_total)
} else {
  sprintf("GGDC 3.0 Empirical Validation Across %d Stratified Bacterial Genome Pairs",
          train_statistics$pair_total)
}
main_subtitle_text <- "Default --preset ggdc3 (blastn, word-size 38, aln_len, btop_query_only, dust no, soft-masking false) with native log-distance GLM (GGDC3_VALIDATED_N56)"

render_validation_figure <- function() {
  grid.newpage()
  pushViewport(viewport(
    layout = grid.layout(
      nrow = 2L,
      ncol = 3L,
      heights = unit(c(0.095, 0.905), "npc"),
      widths = unit(c(1.0, 1.0, 1.12), "null")
    )
  ))

  pushViewport(viewport(layout.pos.row = 1L, layout.pos.col = 1:3))
  grid.rect(gp = gpar(fill = "white", col = NA))
  grid.text(
    main_title_text,
    x = unit(0.015, "npc"),
    y = unit(0.68, "npc"),
    just = c("left", "center"),
    gp = gpar(fontsize = 13.2, fontface = "bold", col = "#111111")
  )
  grid.text(
    main_subtitle_text,
    x = unit(0.015, "npc"),
    y = unit(0.24, "npc"),
    just = c("left", "center"),
    gp = gpar(fontsize = 8.9, col = "#444444")
  )
  popViewport()

  print(panel_a, vp = viewport(layout.pos.row = 2L, layout.pos.col = 1L))
  print(panel_b, vp = viewport(layout.pos.row = 2L, layout.pos.col = 2L))
  print(panel_c, vp = viewport(layout.pos.row = 2L, layout.pos.col = 3L))
  popViewport()
}

dir.create(dirname(cli_options$`out-pdf`), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(cli_options$`out-png`), recursive = TRUE, showWarnings = FALSE)

pdf(cli_options$`out-pdf`, width = 16.5, height = 5.9, bg = "white", useDingbats = FALSE)
render_validation_figure()
invisible(dev.off())

png(cli_options$`out-png`, width = 16.5, height = 5.9, units = "in", res = 300, bg = "white")
render_validation_figure()
invisible(dev.off())

cat(sprintf(
  "[plot_ggdc_validation.R] Wrote figure -> %s & %s (calib_n=%d%s, profiles=%d)\n",
  cli_options$`out-pdf`,
  cli_options$`out-png`,
  train_statistics$pair_total,
  if (has_holdout) sprintf(", holdout_n=%d", holdout_statistics$pair_total) else "",
  nrow(pareto_table)
))
