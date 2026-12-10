#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
  library(jsonlite)
})

option_list <- list(
  make_option("--input-tsv", type = "character", default = "04_results/benchmarks/genome_scaling_2_to_128.tsv",
              help = "Input genome scaling benchmark TSV [default %default]"),
  make_option("--summary-json", type = "character", default = "04_results/benchmarks/genome_scaling_summary.json",
              help = "Optional scaling summary JSON [default %default]"),
  make_option("--ram-comparison-tsv", type = "character", default = NULL,
              help = "Optional before-vs-after RAM optimization TSV overlay for Panel C [default none]"),
  make_option("--out-pdf", type = "character", default = "04_results/benchmarks/genome_scaling_figure.pdf",
              help = "Output vector PDF figure [default %default]"),
  make_option("--out-png", type = "character", default = "04_results/benchmarks/genome_scaling_figure.png",
              help = "Output 300-dpi PNG figure [default %default]")
)
cli_options <- parse_args(OptionParser(option_list = option_list))

scaling_data <- fread(cli_options$`input-tsv`)
if (nrow(scaling_data) == 0L) {
  stop("Input scaling TSV contains zero rows.")
}

track_order_levels <- c(
  "microbacterium_prefiltered",
  "microbacterium_unprefiltered",
  "streptomyces_prefiltered",
  "streptomyces_unprefiltered"
)
track_display_map <- c(
  microbacterium_prefiltered = "Microbacterium (~3.5 Mb) - Prefiltered (ANI>=80, AF>=5)",
  microbacterium_unprefiltered = "Microbacterium (~3.5 Mb) - Unprefiltered",
  streptomyces_prefiltered = "Streptomyces (~8.3 Mb) - Prefiltered (ANI>=85, AF>=5)",
  streptomyces_unprefiltered = "Streptomyces (~8.3 Mb) - Unprefiltered"
)
track_facet_map <- c(
  microbacterium_prefiltered = "Microbacterium (Prefiltered)",
  microbacterium_unprefiltered = "Microbacterium (Unprefiltered)",
  streptomyces_prefiltered = "Streptomyces (Prefiltered)",
  streptomyces_unprefiltered = "Streptomyces (Unprefiltered)"
)

scaling_data[, track_key := factor(track, levels = track_order_levels)]
scaling_data[, track_label := factor(track_display_map[track], levels = track_display_map[track_order_levels])]
scaling_data[, facet_label := factor(track_facet_map[track], levels = track_facet_map[track_order_levels])]
scaling_data[, cohort_label := ifelse(grepl("^microbacterium", track), "Microbacterium (~3.5 Mb)", "Streptomyces (~8.3 Mb)")]
scaling_data[, mode_label := ifelse(grepl("_prefiltered$", track), "Prefiltered (skani 2D)", "Unprefiltered (All Pairs)")]
setorder(scaling_data, track_key, n_genomes)

# Okabe-Ito colorblind-safe palette
track_colors <- c(
  "Microbacterium (~3.5 Mb) - Prefiltered (ANI>=80, AF>=5)" = "#0072B2",
  "Microbacterium (~3.5 Mb) - Unprefiltered" = "#0072B2",
  "Streptomyces (~8.3 Mb) - Prefiltered (ANI>=85, AF>=5)" = "#D55E00",
  "Streptomyces (~8.3 Mb) - Unprefiltered" = "#D55E00"
)
track_linetypes <- c(
  "Microbacterium (~3.5 Mb) - Prefiltered (ANI>=80, AF>=5)" = "solid",
  "Microbacterium (~3.5 Mb) - Unprefiltered" = "22",
  "Streptomyces (~8.3 Mb) - Prefiltered (ANI>=85, AF>=5)" = "solid",
  "Streptomyces (~8.3 Mb) - Unprefiltered" = "22"
)
track_shapes <- c(
  "Microbacterium (~3.5 Mb) - Prefiltered (ANI>=80, AF>=5)" = 16,
  "Microbacterium (~3.5 Mb) - Unprefiltered" = 17,
  "Streptomyces (~8.3 Mb) - Prefiltered (ANI>=85, AF>=5)" = 16,
  "Streptomyces (~8.3 Mb) - Unprefiltered" = 17
)

# Compute power-law exponents (T ~ N^alpha over N >= 16) for Panel A annotations
exponent_rows <- lapply(track_order_levels, function(track_id) {
  fit_subset <- scaling_data[track == track_id & n_genomes >= 16L & wall_clock_sec > 0]
  if (nrow(fit_subset) < 2L) {
    fit_subset <- scaling_data[track == track_id & wall_clock_sec > 0]
  }
  alpha_estimate <- NA_real_
  r_squared_estimate <- NA_real_
  if (nrow(fit_subset) >= 2L) {
    power_model <- lm(log(wall_clock_sec) ~ log(n_genomes), data = fit_subset)
    alpha_estimate <- unname(coef(power_model)[["log(n_genomes)"]])
    r_squared_estimate <- summary(power_model)$r.squared
  }
  data.table(
    track = track_id,
    short_name = track_facet_map[track_id],
    alpha = alpha_estimate,
    r_squared = r_squared_estimate
  )
})
exponent_table <- rbindlist(exponent_rows)
exponent_text <- paste(
  sprintf(
    "%s: alpha = %.2f (R2=%.3f)",
    c("Microbact. prefilt.", "Microbact. all-pairs", "Streptomyces prefilt.", "Streptomyces all-pairs"),
    exponent_table$alpha,
    exponent_table$r_squared
  ),
  collapse = "\n"
)

# Reference O(N^2) slope anchored cleanly above the unprefiltered curves
anchor_n16 <- scaling_data[track == "streptomyces_unprefiltered" & n_genomes == 16L]
anchor_wall <- if (nrow(anchor_n16) == 1L) {
  anchor_n16$wall_clock_sec[1L] * 1.45
} else {
  max(scaling_data[n_genomes == min(n_genomes)]$wall_clock_sec) * 1.45
}
anchor_size <- if (nrow(anchor_n16) == 1L) 16.0 else min(scaling_data$n_genomes)
x_reference_grid <- sort(unique(scaling_data$n_genomes))
reference_curve_table <- data.table(
  n_genomes = x_reference_grid,
  wall_clock_sec = anchor_wall * (x_reference_grid / anchor_size)^2
)

# Compute speedup brackets at max N (normally 128)
max_genome_count <- max(scaling_data$n_genomes)
build_speedup_callout <- function(cohort_prefix, cohort_short, x_offset_multiplier, bracket_color) {
  prefiltered_row <- scaling_data[track == paste0(cohort_prefix, "_prefiltered") & n_genomes == max_genome_count]
  unprefiltered_row <- scaling_data[track == paste0(cohort_prefix, "_unprefiltered") & n_genomes == max_genome_count]
  if (nrow(prefiltered_row) != 1L || nrow(unprefiltered_row) != 1L) {
    return(NULL)
  }
  y_low <- prefiltered_row$wall_clock_sec[1L]
  y_high <- unprefiltered_row$wall_clock_sec[1L]
  speedup_ratio <- y_high / y_low
  data.table(
    cohort = cohort_short,
    x_bracket = max_genome_count * x_offset_multiplier,
    x_label = max_genome_count * (x_offset_multiplier + 0.08),
    y_low = y_low,
    y_high = y_high,
    y_mid = sqrt(y_low * y_high),
    color_hex = bracket_color,
    label_text = sprintf("%s\n%.2fx faster\n(%.1fs vs %.1fs)", cohort_short, speedup_ratio, y_low, y_high)
  )
}
callout_microbacterium <- build_speedup_callout("microbacterium", "Microbact.", 1.12, "#0072B2")
callout_streptomyces <- build_speedup_callout("streptomyces", "Strepto.", 1.12, "#D55E00")
callout_table <- rbindlist(Filter(Negate(is.null), list(callout_microbacterium, callout_streptomyces)))

y_min_limit <- min(scaling_data$wall_clock_sec, reference_curve_table$wall_clock_sec) * 0.7
y_max_limit <- max(scaling_data$wall_clock_sec, reference_curve_table$wall_clock_sec) * 1.95

panel_base_theme <- theme_bw(base_size = 10.5) +
  theme(
    panel.background = element_rect(fill = "white", color = "#333333", linewidth = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    axis.title = element_text(face = "bold", size = 9.8, color = "#1A1A1A"),
    axis.text = element_text(size = 8.6, color = "#222222"),
    plot.title = element_text(face = "bold", size = 11.2, hjust = 0, color = "#111111"),
    plot.subtitle = element_text(size = 8.4, hjust = 0, color = "#444444"),
    strip.background = element_rect(fill = "#F5F7FA", color = "#CCCCCC", linewidth = 0.4),
    strip.text = element_text(face = "bold", size = 8.2, color = "#1A1A1A"),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

# --- Panel A: Wall-Clock Scaling (log-log) ---
panel_a <- ggplot(scaling_data, aes(x = n_genomes, y = wall_clock_sec)) +
  geom_line(
    data = reference_curve_table,
    aes(x = n_genomes, y = wall_clock_sec),
    inherit.aes = FALSE,
    linetype = "dotted",
    color = "#6E6E6E",
    linewidth = 0.65
  ) +
  geom_line(
    aes(color = track_label, linetype = track_label, group = track_label),
    linewidth = 0.95
  ) +
  geom_point(
    aes(color = track_label, shape = track_label),
    size = 2.4
  ) +
  annotate(
    "text",
    x = min(scaling_data$n_genomes),
    y = y_max_limit * 0.96,
    label = paste0("Power-law fit (N >= 16):\n", exponent_text),
    hjust = 0,
    vjust = 1,
    size = 2.65,
    color = "#222222",
    family = "sans"
  ) +
  annotate(
    "text",
    x = max_genome_count * 0.92,
    y = tail(reference_curve_table$wall_clock_sec, 1L) * 1.15,
    label = "O(N^2) ref.",
    hjust = 1,
    vjust = 0,
    size = 2.6,
    fontface = "italic",
    color = "#555555"
  )

if (nrow(callout_table) > 0L) {
  for (row_index in seq_len(nrow(callout_table))) {
    callout_row <- callout_table[row_index]
    panel_a <- panel_a +
      annotate(
        "segment",
        x = callout_row$x_bracket,
        xend = callout_row$x_bracket,
        y = callout_row$y_low,
        yend = callout_row$y_high,
        color = callout_row$color_hex,
        linewidth = 0.75,
        arrow = arrow(ends = "both", type = "closed", length = unit(0.09, "inches"))
      ) +
      annotate(
        "text",
        x = callout_row$x_label,
        y = callout_row$y_mid,
        label = callout_row$label_text,
        hjust = 0,
        vjust = 0.5,
        size = 2.55,
        fontface = "bold",
        color = callout_row$color_hex
      )
  }
}

panel_a <- panel_a +
  scale_x_continuous(
    trans = "log2",
    breaks = c(2, 4, 8, 16, 32, 64, 128),
    expand = expansion(mult = c(0.05, 0.42))
  ) +
  scale_y_log10(
    limits = c(y_min_limit, y_max_limit),
    breaks = c(0.1, 0.5, 1, 5, 10, 50, 100, 500, 1000, 5000, 10000),
    labels = label_number(drop0trailing = TRUE)
  ) +
  scale_color_manual(values = track_colors, name = NULL) +
  scale_linetype_manual(values = track_linetypes, name = NULL) +
  scale_shape_manual(values = track_shapes, name = NULL) +
  labs(
    title = "A   Wall-Clock Scaling (log-log, N = 2..128)",
    subtitle = "18 pair workers x 1 thread (--preset ggdc3 --bootstrap 100 --no-cache)",
    x = "Genomes (N)",
    y = "Wall-Clock Time (s)"
  ) +
  panel_base_theme +
  theme(
    legend.position = "bottom",
    legend.direction = "vertical",
    legend.text = element_text(size = 7.6),
    legend.key.width = unit(1.4, "lines"),
    legend.key.height = unit(0.7, "lines"),
    legend.margin = margin(t = 2, b = 0)
  ) +
  guides(
    color = guide_legend(ncol = 1L, override.aes = list(linewidth = 0.9, size = 2.2)),
    linetype = guide_legend(ncol = 1L),
    shape = guide_legend(ncol = 1L)
  )

# --- Panel B: Wall-Equivalent Pipeline Phase Share ---
phase_table <- copy(scaling_data)
phase_table[, pre_pool_raw_sec := (fasta_qc_ms + skani_ms + makedb_ms) / 1000.0]
phase_table[, pre_pool_scale := ifelse(pre_pool_raw_sec > wall_clock_sec & pre_pool_raw_sec > 0, wall_clock_sec / pre_pool_raw_sec, 1.0)]
phase_table[, qc_wall_sec := (fasta_qc_ms / 1000.0) * pre_pool_scale]
phase_table[, skani_wall_sec := (skani_ms / 1000.0) * pre_pool_scale]
phase_table[, makedb_wall_sec := (makedb_ms / 1000.0) * pre_pool_scale]
phase_table[, pool_wall_sec := pmax(wall_clock_sec - (qc_wall_sec + skani_wall_sec + makedb_wall_sec), 0.0)]
phase_table[, worker_sum_ms := pmax(align_ms_sum + hsp_trim_ms_sum + bootstrap_ms_sum, 1.0)]
phase_table[, blastn_wall_sec := pool_wall_sec * (align_ms_sum / worker_sum_ms)]
phase_table[, rust_wall_sec := pool_wall_sec * ((hsp_trim_ms_sum + bootstrap_ms_sum) / worker_sum_ms)]

phase_long <- melt(
  phase_table,
  id.vars = c("facet_label", "n_genomes", "wall_clock_sec"),
  measure.vars = c("qc_wall_sec", "skani_wall_sec", "makedb_wall_sec", "rust_wall_sec", "blastn_wall_sec"),
  variable.name = "phase_var",
  value.name = "phase_sec"
)
phase_name_map <- c(
  qc_wall_sec = "FASTA QC",
  skani_wall_sec = "skani",
  makedb_wall_sec = "Parallel makeblastdb",
  rust_wall_sec = "Rust trim + bootstrap",
  blastn_wall_sec = "blastn"
)
phase_levels <- c("FASTA QC", "skani", "Parallel makeblastdb", "Rust trim + bootstrap", "blastn")
phase_long[, phase_label := factor(phase_name_map[as.character(phase_var)], levels = phase_levels)]
phase_long[, share_pct := 100.0 * phase_sec / pmax(wall_clock_sec, 1e-6)]
phase_long[, n_factor := factor(n_genomes, levels = sort(unique(scaling_data$n_genomes)))]

phase_palette <- c(
  "FASTA QC" = "#56B4E9",
  "skani" = "#009E73",
  "Parallel makeblastdb" = "#E69F00",
  "Rust trim + bootstrap" = "#CC79A7",
  "blastn" = "#2B4C7E"
)

panel_b <- ggplot(phase_long, aes(x = n_factor, y = share_pct, fill = phase_label)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.18) +
  facet_wrap(~facet_label, ncol = 2L) +
  scale_fill_manual(values = phase_palette, name = NULL) +
  scale_y_continuous(
    limits = c(0, 100.5),
    breaks = c(0, 25, 50, 75, 100),
    expand = c(0, 0)
  ) +
  labs(
    title = "B   Wall-Equivalent Pipeline Phase Share",
    subtitle = "Rust trim + bootstrap <= 1.2% across all N; non-BLAST phases < 4.6% at N = 128",
    x = "Genomes (N)",
    y = "Share of Wall Time (%)"
  ) +
  panel_base_theme +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 7.6),
    legend.key.size = unit(0.65, "lines"),
    legend.margin = margin(t = 2, b = 0),
    axis.text.x = element_text(size = 7.8)
  ) +
  guides(fill = guide_legend(nrow = 2L, byrow = TRUE))

# --- Panel C: Peak Memory (RSS) Scaling ---
has_ram_overlay <- !is.null(cli_options$`ram-comparison-tsv`) && nzchar(cli_options$`ram-comparison-tsv`)
ram_overlay_table <- NULL
if (has_ram_overlay) {
  if (!file.exists(cli_options$`ram-comparison-tsv`)) {
    stop("Missing --ram-comparison-tsv: ", cli_options$`ram-comparison-tsv`)
  }
  ram_overlay_table <- fread(cli_options$`ram-comparison-tsv`)
  required_ram_columns <- c("track", "n_genomes", "peak_rss_before_mb", "peak_rss_after_mb", "rss_reduction_pct")
  missing_ram_columns <- setdiff(required_ram_columns, names(ram_overlay_table))
  if (length(missing_ram_columns) > 0L) {
    stop("Missing columns in --ram-comparison-tsv: ", paste(missing_ram_columns, collapse = ", "))
  }
  ram_overlay_table[, cohort_color := ifelse(grepl("^microbacterium", track), "#0072B2", "#D55E00")]
  ram_overlay_table[, short_cohort := ifelse(grepl("^microbacterium", track), "Microbact.", "Strepto.")]
  setorder(ram_overlay_table, track, n_genomes)
}

peak_rss_max <- max(
  c(scaling_data$peak_rss_mb, if (has_ram_overlay) ram_overlay_table$peak_rss_after_mb else numeric(0)),
  na.rm = TRUE
)
peak_row <- scaling_data[which.max(peak_rss_mb)]

if (has_ram_overlay) {
  pre_rss_table <- copy(scaling_data)
  pre_rss_table[, series_label := ifelse(
    grepl("^microbacterium", track),
    ifelse(grepl("_prefiltered$", track),
           "Microbact. pre-refactor (prefilt.)",
           "Microbact. pre-refactor (all-pairs)"),
    ifelse(grepl("_prefiltered$", track),
           "Strepto. pre-refactor (prefilt.)",
           "Strepto. pre-refactor (all-pairs)")
  )]
  post_rss_table <- ram_overlay_table[, .(
    track = track,
    n_genomes = as.numeric(n_genomes),
    peak_rss_mb = as.numeric(peak_rss_after_mb),
    series_label = ifelse(
      grepl("^microbacterium", track),
      "Microbact. zero-retention (prefilt.)",
      "Strepto. zero-retention (prefilt.)"
    )
  )]
  rss_series_levels <- c(
    "Strepto. pre-refactor (all-pairs)",
    "Strepto. pre-refactor (prefilt.)",
    "Strepto. zero-retention (prefilt.)",
    "Microbact. pre-refactor (all-pairs)",
    "Microbact. pre-refactor (prefilt.)",
    "Microbact. zero-retention (prefilt.)"
  )
  rss_plot_table <- rbindlist(list(
    pre_rss_table[, .(track, n_genomes = as.numeric(n_genomes), peak_rss_mb = as.numeric(peak_rss_mb), series_label)],
    post_rss_table
  ))
  rss_plot_table[, series_factor := factor(series_label, levels = rss_series_levels)]
  rss_series_colors <- c(
    "Strepto. pre-refactor (all-pairs)" = "#E8A47C",
    "Strepto. pre-refactor (prefilt.)" = "#E08754",
    "Strepto. zero-retention (prefilt.)" = "#D55E00",
    "Microbact. pre-refactor (all-pairs)" = "#7FB6D9",
    "Microbact. pre-refactor (prefilt.)" = "#559EC9",
    "Microbact. zero-retention (prefilt.)" = "#0072B2"
  )
  rss_series_linetypes <- c(
    "Strepto. pre-refactor (all-pairs)" = "22",
    "Strepto. pre-refactor (prefilt.)" = "42",
    "Strepto. zero-retention (prefilt.)" = "solid",
    "Microbact. pre-refactor (all-pairs)" = "22",
    "Microbact. pre-refactor (prefilt.)" = "42",
    "Microbact. zero-retention (prefilt.)" = "solid"
  )
  rss_series_shapes <- c(
    "Strepto. pre-refactor (all-pairs)" = 2,
    "Strepto. pre-refactor (prefilt.)" = 1,
    "Strepto. zero-retention (prefilt.)" = 18,
    "Microbact. pre-refactor (all-pairs)" = 2,
    "Microbact. pre-refactor (prefilt.)" = 1,
    "Microbact. zero-retention (prefilt.)" = 18
  )
  rss_series_sizes <- c(
    "Strepto. pre-refactor (all-pairs)" = 1.9,
    "Strepto. pre-refactor (prefilt.)" = 2.0,
    "Strepto. zero-retention (prefilt.)" = 3.2,
    "Microbact. pre-refactor (all-pairs)" = 1.9,
    "Microbact. pre-refactor (prefilt.)" = 2.0,
    "Microbact. zero-retention (prefilt.)" = 3.2
  )

  panel_c <- ggplot(rss_plot_table, aes(x = n_genomes, y = peak_rss_mb)) +
    geom_line(
      aes(color = series_factor, linetype = series_factor, group = series_factor),
      linewidth = 0.85
    ) +
    geom_point(
      aes(color = series_factor, shape = series_factor, size = series_factor)
    )

  max_overlay_genomes <- max(ram_overlay_table$n_genomes)
  arrow_rows <- ram_overlay_table[n_genomes == max_overlay_genomes]
  for (arrow_index in seq_len(nrow(arrow_rows))) {
    arrow_entry <- arrow_rows[arrow_index]
    x_shift_multiplier <- if (grepl("^strepto", arrow_entry$track)) 1.12 else 1.24
    y_mid_linear <- 0.5 * (arrow_entry$peak_rss_before_mb + arrow_entry$peak_rss_after_mb)
    panel_c <- panel_c +
      annotate(
        "segment",
        x = arrow_entry$n_genomes * x_shift_multiplier,
        xend = arrow_entry$n_genomes * x_shift_multiplier,
        y = arrow_entry$peak_rss_before_mb,
        yend = arrow_entry$peak_rss_after_mb,
        color = arrow_entry$cohort_color,
        linewidth = 0.72,
        arrow = arrow(ends = "last", type = "closed", length = unit(0.08, "inches"))
      ) +
      annotate(
        "text",
        x = arrow_entry$n_genomes * (x_shift_multiplier + 0.08),
        y = y_mid_linear,
        label = sprintf("-%0.1f%%\n(%.0f MB)", arrow_entry$rss_reduction_pct, arrow_entry$peak_rss_after_mb),
        hjust = 0,
        vjust = 0.5,
        size = 2.40,
        fontface = "bold",
        color = arrow_entry$cohort_color,
        lineheight = 0.92
      )
  }

  reduction_range <- range(arrow_rows$rss_reduction_pct, na.rm = TRUE)
  ram_subtitle_text <- if (length(unique(round(reduction_range, 1L))) == 1L) {
    sprintf("Zero-retention streaming cuts N = %d RSS by %.1f%%", max_overlay_genomes, reduction_range[1L])
  } else {
    sprintf("Zero-retention streaming cuts N = %d RSS by %.1f%%-%.1f%%", max_overlay_genomes, reduction_range[1L], reduction_range[2L])
  }

  panel_c <- panel_c +
    annotate(
      "text",
      x = peak_row$n_genomes[1L] * 0.94,
      y = peak_rss_max * 1.04,
      label = sprintf("Pre: %.0f MB (N=%d)", peak_rss_max, peak_row$n_genomes[1L]),
      hjust = 1.0,
      vjust = 0,
      size = 2.50,
      color = "#444444"
    ) +
    scale_x_continuous(
      trans = "log2",
      breaks = c(2, 4, 8, 16, 32, 64, 128),
      expand = expansion(mult = c(0.06, 0.44))
    ) +
    scale_y_continuous(
      limits = c(0, peak_rss_max * 1.18),
      expand = c(0, 0),
      labels = label_comma()
    ) +
    scale_color_manual(values = rss_series_colors, name = NULL) +
    scale_linetype_manual(values = rss_series_linetypes, name = NULL) +
    scale_shape_manual(values = rss_series_shapes, name = NULL) +
    scale_size_manual(values = rss_series_sizes, name = NULL) +
    labs(
      title = "C   Peak Memory Scaling (Pre vs. Post)",
      subtitle = ram_subtitle_text,
      x = "Genomes (N)",
      y = "Peak RSS (MB)"
    ) +
    panel_base_theme +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.text = element_text(size = 6.9),
      legend.key.width = unit(1.15, "lines"),
      legend.key.height = unit(0.68, "lines"),
      legend.margin = margin(t = 2, b = 0)
    ) +
    guides(
      color = guide_legend(ncol = 2L, byrow = FALSE, override.aes = list(linewidth = 0.85)),
      linetype = guide_legend(ncol = 2L, byrow = FALSE),
      shape = guide_legend(ncol = 2L, byrow = FALSE),
      size = guide_legend(ncol = 2L, byrow = FALSE)
    )
} else {
  panel_c <- ggplot(scaling_data, aes(x = n_genomes, y = peak_rss_mb)) +
    geom_line(
      aes(color = track_label, linetype = track_label, group = track_label),
      linewidth = 0.95
    ) +
    geom_point(
      aes(color = track_label, shape = track_label),
      size = 2.4
    ) +
    annotate(
      "text",
      x = peak_row$n_genomes[1L] * 0.94,
      y = peak_rss_max * 1.04,
      label = sprintf("Peak: %.0f MB\n(%s, N=%d)", peak_rss_max, ifelse(grepl("^strepto", peak_row$track[1L]), "Strepto.", "Microbact."), peak_row$n_genomes[1L]),
      hjust = 1.0,
      vjust = 0,
      size = 2.65,
      fontface = "bold",
      color = "#222222"
    ) +
    scale_x_continuous(
      trans = "log2",
      breaks = c(2, 4, 8, 16, 32, 64, 128),
      expand = expansion(mult = c(0.06, 0.08))
    ) +
    scale_y_continuous(
      limits = c(0, peak_rss_max * 1.22),
      expand = c(0, 0),
      labels = label_comma()
    ) +
    scale_color_manual(values = track_colors, name = NULL) +
    scale_linetype_manual(values = track_linetypes, name = NULL) +
    scale_shape_manual(values = track_shapes, name = NULL) +
    labs(
      title = "C   Peak Memory Scaling (N = 2..128)",
      subtitle = "Bounded streaming RSS through 8,128 unordered pairs",
      x = "Genomes (N)",
      y = "Peak RSS (MB)"
    ) +
    panel_base_theme +
    theme(
      legend.position = "bottom",
      legend.direction = "vertical",
      legend.text = element_text(size = 7.6),
      legend.key.width = unit(1.4, "lines"),
      legend.key.height = unit(0.7, "lines"),
      legend.margin = margin(t = 2, b = 0)
    ) +
    guides(
      color = guide_legend(ncol = 1L, override.aes = list(linewidth = 0.9, size = 2.2)),
      linetype = guide_legend(ncol = 1L),
      shape = guide_legend(ncol = 1L)
    )
}

render_figure_to_device <- function() {
  grid.newpage()
  pushViewport(viewport(
    layout = grid.layout(
      nrow = 2L,
      ncol = 3L,
      heights = unit(c(0.09, 0.91), "npc"),
      widths = unit(c(1.12, 1.12, if (has_ram_overlay) 1.14 else 0.93), "null")
    )
  ))

  pushViewport(viewport(layout.pos.row = 1L, layout.pos.col = 1:3))
  grid.rect(gp = gpar(fill = "white", col = NA))
  grid.text(
    "Empirical All-vs-All GBDP Scaling Across 2 to 128 Bacterial Genomes (8,128 Pairs)",
    x = unit(0.015, "npc"),
    y = unit(0.68, "npc"),
    just = c("left", "center"),
    gp = gpar(fontsize = 13.5, fontface = "bold", col = "#111111")
  )
  grid.text(
    "Tracks: Microbacterium (~3.5 Mb) & Streptomyces (~8.3 Mb high-GC) | dddh --preset ggdc3 --calibrate --ani --bootstrap 100 --jobs 18 --threads-per-blast 1 --no-cache",
    x = unit(0.015, "npc"),
    y = unit(0.24, "npc"),
    just = c("left", "center"),
    gp = gpar(fontsize = 9.2, col = "#444444")
  )
  popViewport()

  print(panel_a, vp = viewport(layout.pos.row = 2L, layout.pos.col = 1L))
  print(panel_b, vp = viewport(layout.pos.row = 2L, layout.pos.col = 2L))
  print(panel_c, vp = viewport(layout.pos.row = 2L, layout.pos.col = 3L))
  popViewport()
}

dir.create(dirname(cli_options$`out-pdf`), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(cli_options$`out-png`), recursive = TRUE, showWarnings = FALSE)

pdf(cli_options$`out-pdf`, width = 16.5, height = 5.8, bg = "white", useDingbats = FALSE)
render_figure_to_device()
invisible(dev.off())

png(cli_options$`out-png`, width = 16.5, height = 5.8, units = "in", res = 300, bg = "white")
render_figure_to_device()
invisible(dev.off())

cat(sprintf(
  "[plot_scaling_benchmark.R] Wrote figure -> %s & %s\n",
  cli_options$`out-pdf`,
  cli_options$`out-png`
))
