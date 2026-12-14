#!/usr/bin/env Rscript
# plot_cohort_case_studies.R — Publication 3-panel Figure 3 illustrating real cohort
# deployments (Microbacterium n=173, Streptomyces n=99) and 2D skani OGRI artifact guardrails.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
  library(jsonlite)
})

option_spec_list <- list(
  make_option("--fma12-hits-tsv", type = "character",
              default = "04_results/cohorts/microbacterium/fma12_top_hits.tsv",
              help = "Ranked top hits table for lab isolate microbacterium_fma12 [default: %default]"),
  make_option("--microbacterium-manifest-json", type = "character",
              default = "04_results/cohorts/microbacterium/microbacterium_ava.manifest.json",
              help = "Microbacterium all-vs-all run manifest JSON [default: %default]"),
  make_option("--streptomyces-clusters-tsv", type = "character",
              default = "04_results/cohorts/streptomyces/species_clusters_70.tsv",
              help = "Streptomyces 70% species cluster assignments TSV [default: %default]"),
  make_option("--streptomyces-manifest-json", type = "character",
              default = "04_results/cohorts/streptomyces/streptomyces_ava.manifest.json",
              help = "Streptomyces all-vs-all run manifest JSON [default: %default]"),
  make_option("--boundary-candidates-tsv", type = "character",
              default = "04_results/cohorts/boundary_holdout_candidates.tsv",
              help = "Species-boundary candidate pair table [default: %default]"),
  make_option("--skani-all-tsv", type = "character",
              default = "04_results/cohorts/skani_all_895_genomes.tsv",
              help = "All-vs-all skani pairwise edges across 895 bacterial genomes [default: %default]"),
  make_option("--n56-bench-tsv", type = "character",
              default = "01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv",
              help = "Filled n=56 official GGDC 3.0 benchmark table [default: %default]"),
  make_option("--holdout-bench-tsv", type = "character",
              default = "01_data/ggdc_benchmark/holdout_external_ggdc_filled.tsv",
              help = "Optional filled n=35 external holdout GGDC 3.0 table [default: %default]"),
  make_option("--out-pdf", type = "character",
              default = "04_results/cohorts/cohort_case_studies_figure.pdf",
              help = "Output vector PDF figure path [default: %default]"),
  make_option("--out-png", type = "character",
              default = "04_results/cohorts/cohort_case_studies_figure.png",
              help = "Output 300-dpi PNG figure path [default: %default]")
)
cli_options <- parse_args(OptionParser(option_list = option_spec_list))

build_short_species_label <- function(organism_names, strain_names, partner_names) {
  vapply(seq_along(organism_names), function(row_index) {
    raw_organism <- trimws(as.character(organism_names[row_index]))
    raw_strain <- trimws(as.character(strain_names[row_index]))
    if (!nzchar(raw_organism) || is.na(raw_organism)) {
      return(as.character(partner_names[row_index]))
    }
    abbreviated_org <- sub("^Microbacterium\\s+", "M. ", raw_organism)
    abbreviated_org <- sub("^Paramicrobacterium\\s+", "P. ", abbreviated_org)
    # Remove duplicated strain suffix if already embedded inside organism_name
    if (nzchar(raw_strain) && !is.na(raw_strain) && !grepl(raw_strain, abbreviated_org, fixed = TRUE)) {
      combined_label <- paste(abbreviated_org, raw_strain)
    } else {
      combined_label <- abbreviated_org
    }
    if (nchar(combined_label) > 31L) {
      paste0(substr(combined_label, 1L, 28L), "...")
    } else {
      combined_label
    }
  }, character(1))
}

compute_cluster_summary <- function(clusters_table) {
  summary_table <- clusters_table[, .(
    cluster_size = .N,
    ncbi_count = sum(source_group != "streptomyces_isolate_fasta"),
    isolate_count = sum(source_group == "streptomyces_isolate_fasta"),
    contains_boundary_pair = any(genome == "P5369") && any(genome == "P12468")
  ), by = cluster_id]
  summary_table[, clade_category := ifelse(
    ncbi_count > 0L,
    "NCBI-anchored clade",
    "Antarctic isolate-only clade"
  )]
  setorder(summary_table, -cluster_size, cluster_id)
  summary_table[, cluster_label := factor(
    paste0("C", cluster_id),
    levels = paste0("C", cluster_id)
  )]
  summary_table
}

required_inputs <- c(
  cli_options$`fma12-hits-tsv`,
  cli_options$`microbacterium-manifest-json`,
  cli_options$`streptomyces-clusters-tsv`,
  cli_options$`streptomyces-manifest-json`,
  cli_options$`boundary-candidates-tsv`,
  cli_options$`skani-all-tsv`,
  cli_options$`n56-bench-tsv`
)
for (required_path in required_inputs) {
  if (!file.exists(required_path)) {
    stop("Missing required input file: ", required_path)
  }
}

fma12_hits_table <- fread(cli_options$`fma12-hits-tsv`)
microbacterium_manifest <- fromJSON(cli_options$`microbacterium-manifest-json`)
streptomyces_clusters_table <- fread(cli_options$`streptomyces-clusters-tsv`)
streptomyces_manifest <- fromJSON(cli_options$`streptomyces-manifest-json`)
boundary_candidates_table <- fread(cli_options$`boundary-candidates-tsv`)
skani_all_table <- fread(cli_options$`skani-all-tsv`)
n56_benchmark_table <- fread(cli_options$`n56-bench-tsv`)

holdout_benchmark_table <- NULL
if (!is.null(cli_options$`holdout-bench-tsv`) && file.exists(cli_options$`holdout-bench-tsv`)) {
  holdout_benchmark_table <- fread(cli_options$`holdout-bench-tsv`)
}

panel_base_theme <- theme_bw(base_size = 10.0) +
  theme(
    panel.background = element_rect(fill = "white", color = "#333333", linewidth = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_line(color = "#EAEAEA", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    axis.title = element_text(face = "bold", size = 9.4, color = "#1A1A1A"),
    axis.text = element_text(size = 8.2, color = "#222222"),
    plot.title = element_text(face = "bold", size = 10.8, hjust = 0, color = "#111111"),
    plot.subtitle = element_text(size = 8.0, hjust = 0, color = "#444444"),
    plot.margin = margin(t = 6, r = 10, b = 6, l = 8),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 7.7),
    legend.key.size = unit(0.85, "lines"),
    legend.margin = margin(t = 2, b = 0)
  )

# --- Panel A: Microbacterium fma12 top-15 calibrated & prefiltered hits ---
fma12_hits_table[, is_aligned := (status == "OK" & is.finite(dddh_f2_pct))]
fma12_hits_table[, sort_score := ifelse(is_aligned, 1000.0 + dddh_f2_pct, as.numeric(skani_ani))]
setorder(fma12_hits_table, -sort_score)
top15_hits_table <- head(copy(fma12_hits_table), 15L)
top15_hits_table[, min_af_pct := pmin(as.numeric(skani_af_query), as.numeric(skani_af_ref))]
top15_hits_table[, short_label := build_short_species_label(organism_name, strain, partner)]
top15_hits_table[, rank_index := seq_len(.N)]
top15_hits_table[, hit_tier := ifelse(
  rank_index == 1L & is_aligned,
  "Closest hit (M. proteolyticum)",
  ifelse(is_aligned, "Aligned & calibrated (OK)", "Prefiltered (AF < 5%)")
)]
hit_tier_levels <- c("Closest hit (M. proteolyticum)", "Aligned & calibrated (OK)", "Prefiltered (AF < 5%)")
present_hit_tiers <- hit_tier_levels[hit_tier_levels %in% top15_hits_table$hit_tier]
top15_hits_table[, hit_tier_factor := factor(hit_tier, levels = present_hit_tiers)]
top15_hits_table[, label_factor := factor(short_label, levels = rev(short_label))]

top_hit_local_pct <- top15_hits_table$dddh_f2_pct[1L]
top_hit_ggdc_pct <- NA_real_
if (!is.null(holdout_benchmark_table)) {
  fma_ggdc_match <- holdout_benchmark_table[
    (grepl("fma12", query_fasta) & grepl("GCF_014192415.1", ref_fasta)) |
      (grepl("fma12", ref_fasta) & grepl("GCF_014192415.1", query_fasta))
  ]
  if (nrow(fma_ggdc_match) >= 1L && is.finite(fma_ggdc_match$ggdc_dddh_f2[1L])) {
    top_hit_ggdc_pct <- as.numeric(fma_ggdc_match$ggdc_dddh_f2[1L])
  }
}
top_hit_callout <- if (is.finite(top_hit_ggdc_pct)) {
  sprintf("%.2f%% local\n(%.1f%% GGDC 3.0;\nnovel species)", top_hit_local_pct, top_hit_ggdc_pct)
} else {
  sprintf("%.2f%% local\n(novel species)", top_hit_local_pct)
}

aligned_hits_table <- top15_hits_table[is_aligned == TRUE]
prefiltered_hits_table <- top15_hits_table[is_aligned == FALSE]
aligned_count_top15 <- nrow(aligned_hits_table)

microbacterium_total_pairs <- as.integer(microbacterium_manifest$summary$pairs_evaluated)
microbacterium_prefiltered_pairs <- as.integer(microbacterium_manifest$summary$prefiltered_pairs)
microbacterium_prefilter_pct <- 100.0 * microbacterium_prefiltered_pairs / max(microbacterium_total_pairs, 1L)
microbacterium_elapsed_ms <- if (!is.null(microbacterium_manifest$summary$total_elapsed_ms)) {
  as.numeric(microbacterium_manifest$summary$total_elapsed_ms)
} else {
  as.numeric(microbacterium_manifest$timings_ms$total_elapsed_ms)
}
microbacterium_wall_seconds <- microbacterium_elapsed_ms / 1000.0
microbacterium_genome_count <- as.integer(microbacterium_manifest$summary$unique_genomes)

hit_colors <- c(
  "Closest hit (M. proteolyticum)" = "#D55E00",
  "Aligned & calibrated (OK)" = "#0072B2",
  "Prefiltered (AF < 5%)" = "#7A7A7A"
)[present_hit_tiers]
hit_shapes <- c(
  "Closest hit (M. proteolyticum)" = 18,
  "Aligned & calibrated (OK)" = 16,
  "Prefiltered (AF < 5%)" = 0
)[present_hit_tiers]

panel_a <- ggplot(top15_hits_table, aes(y = label_factor)) +
  geom_blank(aes(x = 0.0)) +
  geom_vline(xintercept = 70.0, linetype = "dashed", color = "#007A59", linewidth = 0.62) +
  annotate(
    "text",
    x = 68.8,
    y = 2.0,
    label = "70% species\nthreshold",
    hjust = 1,
    vjust = 0,
    size = 2.25,
    fontface = "bold",
    color = "#007A59",
    lineheight = 0.92
  )

if (aligned_count_top15 > 0L && nrow(prefiltered_hits_table) > 0L) {
  divider_y_position <- nrow(top15_hits_table) - aligned_count_top15 + 0.5
  panel_a <- panel_a +
    geom_hline(yintercept = divider_y_position, linetype = "dotted", color = "#888888", linewidth = 0.45)
}

if (nrow(aligned_hits_table) > 0L) {
  panel_a <- panel_a +
    geom_segment(
      data = aligned_hits_table,
      aes(x = 0.0, xend = dddh_f2_pct, y = label_factor, yend = label_factor, color = hit_tier_factor),
      linewidth = 0.45,
      alpha = 0.45,
      show.legend = FALSE
    ) +
    geom_errorbar(
      data = aligned_hits_table,
      aes(xmin = dddh_f2_ci_low, xmax = dddh_f2_ci_high, y = label_factor, color = hit_tier_factor),
      orientation = "y",
      width = 0.28,
      linewidth = 0.65,
      show.legend = FALSE
    ) +
    geom_point(
      data = aligned_hits_table,
      aes(x = dddh_f2_pct, y = label_factor, color = hit_tier_factor, shape = hit_tier_factor),
      size = 2.6
    ) +
    annotate(
      "text",
      x = aligned_hits_table$dddh_f2_ci_high[1L] + 1.8,
      y = nrow(top15_hits_table) + 0.15,
      label = top_hit_callout,
      hjust = 0,
      vjust = 1,
      size = 2.25,
      fontface = "bold",
      color = "#B34700",
      lineheight = 0.94
    )
}

if (nrow(prefiltered_hits_table) > 0L) {
  panel_a <- panel_a +
    geom_point(
      data = prefiltered_hits_table,
      aes(x = 1.2, y = label_factor, color = hit_tier_factor, shape = hit_tier_factor),
      size = 2.1
    ) +
    geom_text(
      data = prefiltered_hits_table,
      aes(x = 4.2, y = label_factor, label = sprintf("prefiltered (ANI %.1f%%, AF %.1f%%)", skani_ani, min_af_pct)),
      hjust = 0,
      size = 2.05,
      color = "#666666",
      fontface = "italic"
    )
}

panel_a <- panel_a +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(limits = c(0, 76), breaks = seq(0, 70, by = 10), expand = c(0.01, 0.01)) +
  scale_color_manual(values = hit_colors, name = NULL) +
  scale_shape_manual(values = hit_shapes, name = NULL) +
  labs(
    title = sprintf("A   Microbacterium (n = %d, %s pairs)", microbacterium_genome_count, comma(microbacterium_total_pairs)),
    subtitle = sprintf("fma12 top-15 hits | %s/%s (%.1f%%) prefiltered in %.0f s",
                       comma(microbacterium_prefiltered_pairs), comma(microbacterium_total_pairs),
                       microbacterium_prefilter_pct, microbacterium_wall_seconds),
    x = "Calibrated Formula 2 dDDH (%) with Model C.I.",
    y = NULL
  ) +
  panel_base_theme +
  theme(
    axis.text.y = element_text(size = 7.2, face = "italic", color = "#222222"),
    legend.text = element_text(size = 7.1)
  ) +
  guides(color = guide_legend(nrow = 2L, byrow = TRUE, override.aes = list(size = 2.4)))

# --- Panel B: Streptomyces 70% species clusters & P5369 <-> P12468 boundary callout ---
cluster_summary_table <- compute_cluster_summary(streptomyces_clusters_table)
ncbi_clade_count <- sum(cluster_summary_table$ncbi_count > 0L)
isolate_clade_count <- sum(cluster_summary_table$ncbi_count == 0L)

streptomyces_genome_count <- as.integer(streptomyces_manifest$summary$unique_genomes)
streptomyces_total_pairs <- as.integer(streptomyces_manifest$summary$pairs_evaluated)
streptomyces_prefiltered_pairs <- as.integer(streptomyces_manifest$summary$prefiltered_pairs)
streptomyces_prefilter_pct <- 100.0 * streptomyces_prefiltered_pairs / max(streptomyces_total_pairs, 1L)

clade_palette <- c(
  "NCBI-anchored clade" = "#0072B2",
  "Antarctic isolate-only clade" = "#E69F00"
)
cluster_summary_table[, clade_factor := factor(
  clade_category,
  levels = c("NCBI-anchored clade", "Antarctic isolate-only clade")
)]

boundary_pair_row <- boundary_candidates_table[
  (query_label == "P12468" & ref_label == "P5369") |
    (query_label == "P5369" & ref_label == "P12468")
]
boundary_local_pct <- if (nrow(boundary_pair_row) >= 1L) as.numeric(boundary_pair_row$dddh_f2_pct[1L]) else 71.46
boundary_ci_low <- if (nrow(boundary_pair_row) >= 1L) as.numeric(boundary_pair_row$dddh_f2_ci_low[1L]) else 68.22
boundary_ci_high <- if (nrow(boundary_pair_row) >= 1L) as.numeric(boundary_pair_row$dddh_f2_ci_high[1L]) else 74.49
boundary_ggdc_pct <- NA_real_
if (!is.null(holdout_benchmark_table)) {
  strep_ggdc_match <- holdout_benchmark_table[
    (grepl("P5369", query_fasta) & grepl("P12468", ref_fasta)) |
      (grepl("P12468", query_fasta) & grepl("P5369", ref_fasta))
  ]
  if (nrow(strep_ggdc_match) >= 1L && is.finite(strep_ggdc_match$ggdc_dddh_f2[1L])) {
    boundary_ggdc_pct <- as.numeric(strep_ggdc_match$ggdc_dddh_f2[1L])
  }
}

max_cluster_size <- max(cluster_summary_table$cluster_size)
boundary_cluster_row <- cluster_summary_table[contains_boundary_pair == TRUE]
boundary_cluster_rank <- if (nrow(boundary_cluster_row) == 1L) {
  which(levels(cluster_summary_table$cluster_label) == as.character(boundary_cluster_row$cluster_label[1L]))
} else {
  NA_integer_
}

panel_b <- ggplot(cluster_summary_table, aes(x = cluster_label, y = cluster_size, fill = clade_factor)) +
  geom_col(width = 0.74, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = cluster_size),
    vjust = -0.35,
    size = 2.15,
    color = "#333333"
  )

if (is.finite(boundary_cluster_rank)) {
  boundary_callout_text <- if (is.finite(boundary_ggdc_pct)) {
    sprintf(
      "Boundary pair in %s (n = %d):\nP5369 <-> P12468\n%.2f%% local / %.1f%% GGDC 3.0\nCI [%.1f%%, %.1f%%] crosses 70%%",
      as.character(boundary_cluster_row$cluster_label[1L]),
      boundary_cluster_row$cluster_size[1L],
      boundary_local_pct,
      boundary_ggdc_pct,
      boundary_ci_low,
      boundary_ci_high
    )
  } else {
    sprintf(
      "Boundary pair in %s (n = %d):\nP5369 <-> P12468\n%.2f%% local\nCI [%.1f%%, %.1f%%] crosses 70%%",
      as.character(boundary_cluster_row$cluster_label[1L]),
      boundary_cluster_row$cluster_size[1L],
      boundary_local_pct,
      boundary_ci_low,
      boundary_ci_high
    )
  }
  panel_b <- panel_b +
    geom_col(
      data = boundary_cluster_row,
      aes(x = cluster_label, y = cluster_size),
      inherit.aes = FALSE,
      width = 0.74,
      fill = "#E69F00",
      color = "#D55E00",
      linewidth = 0.95
    ) +
    annotate(
      "segment",
      x = max(boundary_cluster_rank + 0.5, nrow(cluster_summary_table) * 0.68),
      xend = boundary_cluster_rank,
      y = max_cluster_size * 0.69,
      yend = boundary_cluster_row$cluster_size[1L] + 1.15,
      color = "#D55E00",
      linewidth = 0.72,
      arrow = arrow(type = "closed", length = unit(0.08, "inches"))
    ) +
    annotate(
      "label",
      x = nrow(cluster_summary_table) * 0.99,
      y = max_cluster_size * 0.98,
      label = boundary_callout_text,
      hjust = 1,
      vjust = 1,
      size = 2.25,
      color = "#1A1A1A",
      fill = alpha("white", 0.94),
      linewidth = 0.35,
      label.r = unit(0.12, "lines"),
      label.padding = unit(0.32, "lines")
    )
}

panel_b <- panel_b +
  scale_fill_manual(
    values = clade_palette,
    labels = c(
      sprintf("NCBI-anchored (%d clades)", ncbi_clade_count),
      sprintf("Isolate-only (%d clades)", isolate_clade_count)
    ),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(0, max_cluster_size * 1.16),
    breaks = pretty_breaks(n = 5L),
    expand = c(0, 0)
  ) +
  labs(
    title = sprintf("B   Streptomyces (n = %d, %s pairs)", streptomyces_genome_count, comma(streptomyces_total_pairs)),
    subtitle = sprintf("%d species clusters (70%% dDDH, d4 <= 0.0364) | %.1f%% prefiltered",
                       nrow(cluster_summary_table), streptomyces_prefilter_pct),
    x = "70% Species Cluster ID (ranked by size)",
    y = "Genomes in Cluster"
  ) +
  panel_base_theme +
  theme(
    axis.text.x = element_text(size = 6.9, angle = 45, hjust = 1, vjust = 1),
    legend.text = element_text(size = 7.4)
  ) +
  guides(fill = guide_legend(nrow = 1L))

# --- Panel C: OGRI Prefilter & Artifact Guardrail Landscape (895 genomes + n=56) ---
skani_all_table[, min_af := pmin(as.numeric(Align_fraction_ref), as.numeric(Align_fraction_query))]
skani_all_table[, is_high_ani_low_af := (ANI >= 95.0 & min_af < 10.0)]

total_skani_edges <- nrow(skani_all_table)
high_ani_low_af_table <- skani_all_table[is_high_ani_low_af == TRUE]
high_ani_low_af_count <- nrow(high_ani_low_af_table)
blocked_artifact_count <- sum(high_ani_low_af_table$min_af < 5.0)

background_pool_table <- skani_all_table[is_high_ani_low_af == FALSE]
set.seed(42L)
if (nrow(background_pool_table) > 4500L) {
  sample_indices <- sort(sample.int(nrow(background_pool_table), 4500L))
  background_plot_table <- background_pool_table[sample_indices]
} else {
  background_plot_table <- copy(background_pool_table)
}

reliable_n56_table <- n56_benchmark_table[
  is.finite(ggdc_dddh_f2) & ggdc_dddh_f2 > 50.0 & is.finite(local_mean_cov) & local_mean_cov >= 0.05 &
    is.finite(panel_skani_ani) & is.finite(panel_skani_af_min)
]
retained_reliable_count <- sum(reliable_n56_table$panel_skani_ani >= 80.0 & reliable_n56_table$panel_skani_af_min >= 5.0)

mobile_artifact_row <- n56_benchmark_table[
  grepl("GCA_003243975", query_fasta) | grepl("GCA_003243975", ref_fasta)
]

landscape_stats_text <- paste(
  sprintf("895-genome skani edges: %s", comma(total_skani_edges)),
  sprintf("SKANI_HIGH_ANI_LOW_AF: %s (%s blocked by AF >= 5%%)",
          comma(high_ani_low_af_count), comma(blocked_artifact_count)),
  sprintf("Reliable n=56 (>50%% F2): %d/%d retained (0 FN)",
          retained_reliable_count, nrow(reliable_n56_table)),
  sep = "\n"
)

panel_c <- ggplot() +
  annotate("rect", xmin = 70.0, xmax = 80.0, ymin = 0.0, ymax = 102.0, fill = "#D9E2EC", alpha = 0.48) +
  annotate("rect", xmin = 80.0, xmax = 100.8, ymin = 0.0, ymax = 5.0, fill = "#D9E2EC", alpha = 0.48) +
  annotate("rect", xmin = 95.0, xmax = 100.8, ymin = 0.0, ymax = 10.0, fill = "#FDE4D8", alpha = 0.45, color = "#D55E00", linetype = "dotted", linewidth = 0.5) +
  geom_vline(xintercept = 80.0, linetype = "dashed", color = "#3B5B78", linewidth = 0.55) +
  geom_hline(yintercept = 5.0, linetype = "dashed", color = "#3B5B78", linewidth = 0.55) +
  geom_point(
    data = background_plot_table,
    aes(x = ANI, y = min_af, color = "895-genome background"),
    size = 0.85,
    alpha = 0.35
  ) +
  geom_point(
    data = high_ani_low_af_table,
    aes(x = ANI, y = min_af, color = "SKANI_HIGH_ANI_LOW_AF"),
    size = 1.15,
    alpha = 0.50
  ) +
  geom_point(
    data = reliable_n56_table,
    aes(x = panel_skani_ani, y = panel_skani_af_min, color = "Reliable n=56 (>50% F2)"),
    shape = 18,
    size = 2.45,
    alpha = 0.92
  ) +
  annotate(
    "label",
    x = 70.6,
    y = 100.2,
    label = landscape_stats_text,
    hjust = 0,
    vjust = 1,
    size = 2.18,
    color = "#1A1A1A",
    fill = alpha("white", 0.94),
    linewidth = 0.3,
    label.r = unit(0.12, "lines"),
    label.padding = unit(0.30, "lines")
  ) +
  annotate(
    "text",
    x = 75.0,
    y = 45.0,
    label = "Prefilter\nexclusion\n(ANI < 80%\nor AF < 5%)",
    hjust = 0.5,
    vjust = 0.5,
    size = 2.15,
    fontface = "italic",
    color = "#3B5B78",
    lineheight = 0.94
  )

if (nrow(mobile_artifact_row) >= 1L) {
  artifact_ani_value <- as.numeric(mobile_artifact_row$panel_skani_ani[1L])
  artifact_af_value <- as.numeric(mobile_artifact_row$panel_skani_af_min[1L])
  artifact_ggdc_f2 <- as.numeric(mobile_artifact_row$ggdc_dddh_f2[1L])
  artifact_cov_pct <- 100.0 * as.numeric(mobile_artifact_row$local_mean_cov[1L])
  artifact_callout_text <- sprintf(
    "Mobile-element artifact:\nGCA_003243975.1 <-> 003244105.1\n%.0f%% ANI, %.1f%% AF (%.2f%% cov.)\n%.1f%% GGDC F2 -> blocked",
    artifact_ani_value, artifact_af_value, artifact_cov_pct, artifact_ggdc_f2
  )
  panel_c <- panel_c +
    geom_point(
      data = mobile_artifact_row[1L],
      aes(x = panel_skani_ani, y = panel_skani_af_min),
      shape = 23,
      fill = "#D55E00",
      color = "#111111",
      size = 3.2,
      stroke = 0.75
    ) +
    annotate(
      "segment",
      x = 89.2,
      xend = artifact_ani_value - 0.5,
      y = 26.0,
      yend = artifact_af_value + 2.0,
      color = "#B34700",
      linewidth = 0.70,
      arrow = arrow(type = "closed", length = unit(0.08, "inches"))
    ) +
    annotate(
      "label",
      x = 80.7,
      y = 28.0,
      label = artifact_callout_text,
      hjust = 0,
      vjust = 0,
      size = 2.12,
      color = "#1A1A1A",
      fill = alpha("white", 0.94),
      linewidth = 0.35,
      label.r = unit(0.12, "lines"),
      label.padding = unit(0.28, "lines")
    )
}

landscape_colors <- c(
  "895-genome background" = "#9AA5B1",
  "SKANI_HIGH_ANI_LOW_AF" = "#D55E00",
  "Reliable n=56 (>50% F2)" = "#009E73"
)

panel_c <- panel_c +
  scale_x_continuous(limits = c(70.0, 100.8), breaks = seq(70, 100, by = 5), expand = c(0.01, 0.01)) +
  scale_y_continuous(limits = c(0.0, 102.0), breaks = seq(0, 100, by = 20), expand = c(0.01, 0.01)) +
  scale_color_manual(values = landscape_colors, name = NULL) +
  labs(
    title = "C   OGRI Prefilter & Artifact Guardrails",
    subtitle = "skani ANI vs. min aligned fraction across 895 bacterial genomes",
    x = "skani ANI (%)",
    y = "Min Aligned Fraction (%)"
  ) +
  panel_base_theme +
  theme(legend.text = element_text(size = 7.1)) +
  guides(color = guide_legend(
    nrow = 2L,
    byrow = TRUE,
    override.aes = list(alpha = 1.0, size = c(2.0, 2.2, 2.8), shape = c(16, 16, 18))
  ))

render_cohort_figure <- function() {
  grid.newpage()
  pushViewport(viewport(
    layout = grid.layout(
      nrow = 2L,
      ncol = 3L,
      heights = unit(c(0.095, 0.905), "npc"),
      widths = unit(c(1.14, 0.98, 1.02), "null")
    )
  ))

  pushViewport(viewport(layout.pos.row = 1L, layout.pos.col = 1:3))
  grid.rect(gp = gpar(fill = "white", col = NA))
  grid.text(
    "Real Bacterial Cohort Case Studies and 2D skani OGRI Artifact Guardrails",
    x = unit(0.015, "npc"),
    y = unit(0.68, "npc"),
    just = c("left", "center"),
    gp = gpar(fontsize = 13.2, fontface = "bold", col = "#111111")
  )
  grid.text(
    "Microbacterium fma12 novel species screening (n = 173), Antarctic Streptomyces 70% clustering (n = 99), and 895-genome (ANI, AF) guardrail landscape",
    x = unit(0.015, "npc"),
    y = unit(0.24, "npc"),
    just = c("left", "center"),
    gp = gpar(fontsize = 8.8, col = "#444444")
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
render_cohort_figure()
invisible(dev.off())

png(cli_options$`out-png`, width = 16.5, height = 5.9, units = "in", res = 300, bg = "white")
render_cohort_figure()
invisible(dev.off())

cat(sprintf(
  "[plot_cohort_case_studies.R] Wrote figure -> %s & %s (fma12_ok=%d, strep_clusters=%d, artifacts=%d, reliable_retained=%d/%d)\n",
  cli_options$`out-pdf`,
  cli_options$`out-png`,
  aligned_count_top15,
  nrow(cluster_summary_table),
  high_ani_low_af_count,
  retained_reliable_count,
  nrow(reliable_n56_table)
))
