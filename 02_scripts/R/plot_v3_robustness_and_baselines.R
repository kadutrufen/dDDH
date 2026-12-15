#!/usr/bin/env Rscript
# plot_v3_robustness_and_baselines.R — Publication-grade 3-panel Supplementary
# Figure S1: (A) Head-to-head OGRI baseline MAE & runtime on n=35 holdout,
# (B) In-silico draft fragmentation, incompleteness, and contamination stability
# comparing Formula 2 (d4) vs Formula 1 (d0) & Formula 3 (d6), and (C) Shared
# 50 kb mobile-element spike-in guardrail interception.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(scales)
  library(jsonlite)
})

build_publication_theme <- function() {
  theme_bw(base_size = 13.5) +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.4),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "#333333", linewidth = 0.7),
      plot.title = element_text(size = 15.0, face = "bold", color = "#111111", margin = margin(b = 4)),
      plot.subtitle = element_text(size = 11.8, color = "#444444", margin = margin(b = 8)),
      axis.title = element_text(size = 14.5, face = "bold", color = "#111111"),
      axis.text = element_text(size = 12.2, color = "#222222"),
      legend.title = element_text(size = 12.0, face = "bold", color = "#111111"),
      legend.text = element_text(size = 11.5, color = "#222222"),
      legend.background = element_rect(fill = alpha("white", 0.90), color = "#CCCCCC", linewidth = 0.35),
      legend.key.size = unit(0.45, "cm"),
      plot.margin = margin(8, 12, 8, 8)
    )
}

build_panel_a_ogri_baselines <- function(clean_baseline_table, full_baseline_table, summary_json) {
  dddh_frozen_row <- full_baseline_table[grepl("^dddh", method)][1L]
  anib_clean_row <- clean_baseline_table[grepl("Shredded", method)][1L]
  skani_clean_row <- clean_baseline_table[grepl("skani ANI \\(log-div", method)][1L]

  long_metrics <- data.table(
    short_method = factor(
      rep(c("dddh\n(GBDP d4)", "1,020-bp\nANIb", "skani\nANI"), each = 2L),
      levels = c("dddh\n(GBDP d4)", "1,020-bp\nANIb", "skani\nANI")
    ),
    subset_label = factor(
      rep(c("All holdout (n = 35)", "60-80% boundary (n = 11)"), times = 3L),
      levels = c("All holdout (n = 35)", "60-80% boundary (n = 11)")
    ),
    mae_pp = c(
      dddh_frozen_row$holdout_n35_mae_pp, dddh_frozen_row$holdout_boundary_n11_mae_pp,
      anib_clean_row$holdout_n35_mae_pp, anib_clean_row$boundary_n11_mae_pp,
      skani_clean_row$holdout_n35_mae_pp, skani_clean_row$boundary_n11_mae_pp
    )
  )

  runtime_annotations <- data.table(
    short_method = factor(c("dddh\n(GBDP d4)", "1,020-bp\nANIb", "skani\nANI"), levels = c("dddh\n(GBDP d4)", "1,020-bp\nANIb", "skani\nANI")),
    label_y = c(0.32, 0.78, 1.66),
    runtime_text = c(
      sprintf("%.1f s\n(20.3x vs ANIb)", summary_json$dddh_wall_sec_91_pairs),
      sprintf("%.0f s\n(34.7 min)", summary_json$anib_wall_sec_91_pairs),
      sprintf("%.2f s\n(prefilter)", summary_json$skani_wall_sec_91_pairs)
    )
  )

  ggplot(long_metrics, aes(x = short_method, y = mae_pp, fill = subset_label)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.64, color = "#222222", linewidth = 0.35) +
    geom_text(
      aes(label = sprintf("%.3f", mae_pp)),
      position = position_dodge(width = 0.72),
      vjust = -0.45,
      size = 3.7,
      fontface = "bold",
      color = "#111111"
    ) +
    geom_label(
      data = runtime_annotations,
      aes(x = short_method, y = label_y, label = runtime_text),
      inherit.aes = FALSE,
      size = 3.3,
      fill = "#F8FAFC",
      color = "#1F2937",
      linewidth = 0.25,
      lineheight = 0.95
    ) +
    scale_fill_manual(
      name = NULL,
      values = c("All holdout (n = 35)" = "#0072B2", "60-80% boundary (n = 11)" = "#E69F00")
    ) +
    scale_y_continuous(limits = c(0, 1.90), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "A  Holdout Error vs. OGRI Baselines",
      subtitle = "Frozen dddh vs. n = 55 GLMs; 91-pair time (18 jobs)",
      x = NULL,
      y = "Formula 2 dDDH MAE (pp)"
    ) +
    build_publication_theme() +
    theme(
      legend.position = c(0.30, 0.87),
      legend.direction = "vertical"
    )
}

build_panel_b_insilico_stability <- function(stress_summary_table) {
  ordered_levels <- c(
    "100 contigs", "300 contigs", "600 contigs",
    "10% dropped", "25% dropped", "40% dropped",
    "5% foreign DNA", "15% foreign DNA"
  )
  short_level_labels <- c(
    "100 contigs" = "100 ctg",
    "300 contigs" = "300 ctg",
    "600 contigs" = "600 ctg",
    "10% dropped" = "-10% bp",
    "25% dropped" = "-25% bp",
    "40% dropped" = "-40% bp",
    "5% foreign DNA" = "+5% DNA",
    "15% foreign DNA" = "+15% DNA"
  )

  plot_rows <- rbindlist(list(
    stress_summary_table[, .(perturbation_level, formula_label = "Formula 2 (d4, primary)", mean_abs_pp = mean_abs_delta_f2_pp, max_abs_pp = max_abs_delta_f2_pp)],
    stress_summary_table[, .(perturbation_level, formula_label = "Formula 1 (d0, coverage)", mean_abs_pp = mean_abs_delta_f1_pp, max_abs_pp = max_abs_delta_f1_pp)],
    stress_summary_table[, .(perturbation_level, formula_label = "Formula 3 (d6, hybrid)", mean_abs_pp = mean_abs_delta_f3_pp, max_abs_pp = max_abs_delta_f3_pp)]
  ))
  plot_rows[, short_x := factor(short_level_labels[perturbation_level], levels = unname(short_level_labels[ordered_levels]))]
  plot_rows[, formula_label := factor(formula_label, levels = c("Formula 2 (d4, primary)", "Formula 1 (d0, coverage)", "Formula 3 (d6, hybrid)"))]

  ggplot(plot_rows, aes(x = short_x, y = mean_abs_pp, color = formula_label, shape = formula_label, group = formula_label)) +
    geom_vline(xintercept = c(3.5, 6.5), linetype = "dashed", color = "#9CA3AF", linewidth = 0.5) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 3.2) +
    annotate("text", x = 2.0, y = 29.8, label = "Fragmentation", size = 3.5, fontface = "bold", color = "#374151") +
    annotate("text", x = 5.0, y = 29.8, label = "Incompleteness", size = 3.5, fontface = "bold", color = "#374151") +
    annotate("text", x = 7.5, y = 29.8, label = "Contam.", size = 3.5, fontface = "bold", color = "#374151") +
    annotate(
      "label",
      x = 2.0, y = 11.2,
      label = "Formula 2: <=0.57 pp mean\n0/48 species-call flips",
      size = 3.3,
      fontface = "bold",
      fill = "#EFF6FF",
      color = "#005A8D",
      linewidth = 0.3
    ) +
    scale_color_manual(
      name = NULL,
      values = c(
        "Formula 2 (d4, primary)" = "#0072B2",
        "Formula 1 (d0, coverage)" = "#D55E00",
        "Formula 3 (d6, hybrid)" = "#009E73"
      )
    ) +
    scale_shape_manual(
      name = NULL,
      values = c(
        "Formula 2 (d4, primary)" = 16,
        "Formula 1 (d0, coverage)" = 17,
        "Formula 3 (d6, hybrid)" = 15
      )
    ) +
    scale_y_continuous(limits = c(0, 31.5), expand = expansion(mult = c(0.02, 0.02))) +
    labs(
      title = "B  Draft Perturbation Stability",
      subtitle = "Mean |Delta dDDH| across 6 real pairs x 8 stressors",
      x = "In-Silico Perturbation Level",
      y = "Mean |Delta dDDH| (pp)"
    ) +
    build_publication_theme() +
    theme(
      axis.text.x = element_text(angle = 28, hjust = 1, size = 11.2),
      legend.position = c(0.24, 0.76)
    )
}

build_panel_c_mobile_guardrail <- function(mobile_table) {
  unpref_rows <- mobile_table[run_mode == "Unprefiltered"]
  pref_rows <- mobile_table[run_mode != "Unprefiltered" & condition != "Unperturbed unrelated control"]

  pair_label_map <- c(
    Unrelated_Micro_vs_Clost = "Microbacterium\nvs. Clostridium",
    Unrelated_Pseudarth_vs_Pseudom = "Pseudarthrobacter\nvs. Pseudomonas"
  )
  plot_dt <- rbindlist(list(
    unpref_rows[condition == "Unperturbed unrelated control", .(
      pair_label = pair_label_map[pair_tag],
      state = "Unperturbed\ncontrol",
      dddh_plot = dddh_f2_pct,
      annot_text = sprintf("%.1f%%", dddh_f2_pct)
    )],
    unpref_rows[condition != "Unperturbed unrelated control", .(
      pair_label = pair_label_map[pair_tag],
      state = "+50 kb plasmid\n(unguarded F2)",
      dddh_plot = dddh_f2_pct,
      annot_text = sprintf("%.1f%%\n(cov %.1f%%)", dddh_f2_pct, 100 * mean_cov)
    )],
    pref_rows[, .(
      pair_label = pair_label_map[pair_tag],
      state = "+50 kb plasmid\n(2D prefilter)",
      dddh_plot = 0.0,
      annot_text = sprintf("BLOCKED\n(AF %.2f%%)", skani_af_min)
    )]
  ))
  plot_dt[, state := factor(state, levels = c("Unperturbed\ncontrol", "+50 kb plasmid\n(unguarded F2)", "+50 kb plasmid\n(2D prefilter)"))]

  ggplot(plot_dt, aes(x = pair_label, y = dddh_plot, fill = state)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.68, color = "#222222", linewidth = 0.35) +
    geom_hline(yintercept = 70.0, linetype = "dashed", color = "#B91C1C", linewidth = 0.65) +
    annotate("text", x = 1.50, y = 75.0, label = "70% species\ncutoff", hjust = 0.5, size = 3.3, fontface = "bold", color = "#B91C1C", lineheight = 0.92) +
    geom_text(
      aes(y = pmax(dddh_plot, 3.0), label = annot_text),
      position = position_dodge(width = 0.78),
      vjust = -0.35,
      size = 3.1,
      fontface = "bold",
      color = "#111111",
      lineheight = 0.92
    ) +
    scale_fill_manual(
      name = NULL,
      values = c(
        "Unperturbed\ncontrol" = "#64748B",
        "+50 kb plasmid\n(unguarded F2)" = "#D55E00",
        "+50 kb plasmid\n(2D prefilter)" = "#009E73"
      )
    ) +
    scale_y_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 70, 100), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "C  50 kb Mobile-Element Guardrail",
      subtitle = "Cross-phylum pairs: unguarded vs. 2D prefilter",
      x = NULL,
      y = "Reported Formula 2 dDDH (%)"
    ) +
    build_publication_theme() +
    theme(
      legend.position = "bottom",
      legend.margin = margin(t = 2, b = 0),
      legend.text = element_text(size = 10.5)
    )
}

main <- function() {
  clean_baseline <- fread("04_results/v3_experiments/experiment_b/ogri_baseline_clean_n55_fit.tsv")
  full_baseline <- fread("04_results/v3_experiments/experiment_b/ogri_baseline_comparison_summary.tsv")
  exp_b_json <- jsonlite::fromJSON("04_results/v3_experiments/experiment_b/experiment_b_summary.json")
  stress_summary <- fread("04_results/v3_experiments/experiment_c/insilico_stress_summary_by_perturbation.tsv")
  mobile_table <- fread("04_results/v3_experiments/experiment_c/mobile_element_guardrail_results.tsv")

  panel_a <- build_panel_a_ogri_baselines(clean_baseline, full_baseline, exp_b_json)
  panel_b <- build_panel_b_insilico_stability(stress_summary)
  panel_c <- build_panel_c_mobile_guardrail(mobile_table)

  out_pdf <- "04_results/v3_experiments/v3_robustness_and_baselines_figure.pdf"
  out_png <- "04_results/v3_experiments/v3_robustness_and_baselines_figure.png"
  tracked_png <- "03_docs/figures/v3_robustness_and_baselines_figure.png"

  render_composite <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(nrow = 1L, ncol = 3L, widths = unit(c(1.0, 1.15, 1.05), "null"))))
    print(panel_a, vp = viewport(layout.pos.row = 1L, layout.pos.col = 1L))
    print(panel_b, vp = viewport(layout.pos.row = 1L, layout.pos.col = 2L))
    print(panel_c, vp = viewport(layout.pos.row = 1L, layout.pos.col = 3L))
  }

  grDevices::pdf(out_pdf, width = 15.6, height = 5.6, useDingbats = FALSE)
  render_composite()
  grDevices::dev.off()

  grDevices::png(out_png, width = 15.6, height = 5.6, units = "in", res = 300)
  render_composite()
  grDevices::dev.off()

  dir.create(dirname(tracked_png), recursive = TRUE, showWarnings = FALSE)
  file.copy(out_png, tracked_png, overwrite = TRUE)
  cat(sprintf("[plot_v3_robustness_and_baselines.R] Wrote %s, %s, and %s\n", out_pdf, out_png, tracked_png))
}

main()
