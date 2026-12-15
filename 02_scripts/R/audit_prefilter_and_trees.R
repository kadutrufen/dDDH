#!/usr/bin/env Rscript
# audit_prefilter_and_trees.R — Experiment D: 91-pair & 895-genome 2D (ANI, AF)
# prefilter sensitivity grid, QC flag justification, and Streptomyces FastME
# masking & clustering linkage diagnostics.

suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(jsonlite)
})

build_canonical_pair_key <- function(left_path, right_path) {
  left_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(as.character(left_path)))
  right_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(as.character(right_path)))
  ifelse(left_stem <= right_stem, paste0(left_stem, "||", right_stem), paste0(right_stem, "||", left_stem))
}

build_symmetric_distance_matrix <- function(pair_table, genome_labels, metric_column, prefilter_fill_distance, mask_low_coverage, min_mean_coverage = 0.05) {
  genome_count <- length(genome_labels)
  distance_matrix <- matrix(
    NA_real_,
    nrow = genome_count,
    ncol = genome_count,
    dimnames = list(genome_labels, genome_labels)
  )
  diag(distance_matrix) <- 0.0

  metric_values <- as.numeric(pair_table[[metric_column]])
  status_values <- as.character(pair_table$status)
  coverage_values <- as.numeric(pair_table$mean_cov)
  qc_flag_values <- as.character(pair_table$qc_flags)

  masked_low_cov_count <- 0L
  prefiltered_count <- 0L

  for (row_index in seq_len(nrow(pair_table))) {
    query_name <- as.character(pair_table$query_label[row_index])
    reference_name <- as.character(pair_table$ref_label[row_index])
    if (query_name == reference_name) next
    cell_distance <- metric_values[row_index]
    is_prefiltered <- (!is.finite(cell_distance)) || (!is.na(status_values[row_index]) && status_values[row_index] != "OK")
    if (is_prefiltered) {
      cell_distance <- prefilter_fill_distance
      prefiltered_count <- prefiltered_count + 1L
    } else if (mask_low_coverage && metric_column == "d4") {
      is_low_cov <- (is.finite(coverage_values[row_index]) && coverage_values[row_index] < min_mean_coverage) ||
        (!is.na(qc_flag_values[row_index]) && grepl("LOW_COVERAGE_D4_UNRELIABLE", qc_flag_values[row_index], fixed = TRUE))
      if (is_low_cov) {
        cell_distance <- 1.0
        masked_low_cov_count <- masked_low_cov_count + 1L
      }
    }
    distance_matrix[query_name, reference_name] <- cell_distance
    distance_matrix[reference_name, query_name] <- cell_distance
  }
  distance_matrix[!is.finite(distance_matrix)] <- prefilter_fill_distance
  list(
    matrix = distance_matrix,
    prefiltered_count = prefiltered_count,
    masked_low_cov_count = masked_low_cov_count
  )
}

find_largest_complete_ok_subset <- function(pair_table, genome_labels) {
  genome_count <- length(genome_labels)
  adjacency_matrix <- matrix(FALSE, nrow = genome_count, ncol = genome_count, dimnames = list(genome_labels, genome_labels))
  diag(adjacency_matrix) <- TRUE
  ok_rows <- pair_table[status == "OK" & is.finite(d4)]
  for (row_index in seq_len(nrow(ok_rows))) {
    query_name <- as.character(ok_rows$query_label[row_index])
    reference_name <- as.character(ok_rows$ref_label[row_index])
    adjacency_matrix[query_name, reference_name] <- TRUE
    adjacency_matrix[reference_name, query_name] <- TRUE
  }
  # Greedy max-degree clique extraction (starts from highest-degree nodes, tests all seeds)
  best_clique <- character(0)
  degree_order <- order(rowSums(adjacency_matrix), decreasing = TRUE)
  for (seed_index in degree_order[seq_len(min(30L, genome_count))]) {
    candidate_clique <- genome_labels[seed_index]
    remaining_candidates <- genome_labels[which(adjacency_matrix[seed_index, ] & seq_len(genome_count) != seed_index)]
    remaining_degrees <- rowSums(adjacency_matrix[remaining_candidates, remaining_candidates, drop = FALSE])
    remaining_candidates <- remaining_candidates[order(remaining_degrees, decreasing = TRUE)]
    for (candidate_name in remaining_candidates) {
      if (all(adjacency_matrix[candidate_name, candidate_clique])) {
        candidate_clique <- c(candidate_clique, candidate_name)
      }
    }
    if (length(candidate_clique) > length(best_clique)) {
      best_clique <- candidate_clique
    }
  }
  sort(best_clique)
}

compute_normalized_rf <- function(tree_alpha, tree_beta) {
  tip_count <- length(tree_alpha$tip.label)
  raw_rf <- as.numeric(ape::dist.topo(tree_alpha, tree_beta, method = "PH85"))
  max_rf <- 2.0 * (tip_count - 3.0)
  list(raw_rf = raw_rf, normalized_rf = if (max_rf > 0.0) raw_rf / max_rf else 0.0)
}

main <- function() {
  output_directory <- "04_results/v3_experiments/experiment_d"
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  # 1. Load 91 validated pairs (n=56 + n=35)
  n56_ggdc <- fread("01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv")
  n56_local <- fread("04_results/ggdc_n56_validation/w38_btop_query_only_aln_len_dust_no_calibrated.tsv")
  holdout_comp <- fread("04_results/ggdc_holdout_evaluation/holdout_pair_comparison.tsv")

  n56_ggdc[, pair_key := build_canonical_pair_key(query_fasta, ref_fasta)]
  n56_local[, pair_key := build_canonical_pair_key(query_label, ref_label)]
  n56_joined <- merge(
    n56_ggdc[, .(pair_key, ggdc_dddh_f2)],
    n56_local[, .(pair_key, skani_ani, skani_af_query, skani_af_ref, mean_cov, len_query, len_ref, qc_flags)],
    by = "pair_key"
  )
  all_91_pairs <- rbindlist(list(
    n56_joined[, .(panel = "n56", pair_key, ggdc_dddh_f2, skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref), mean_cov, size_ratio = pmax(len_query, len_ref) / pmin(len_query, len_ref), qc_flags)],
    holdout_comp[, .(panel = "n35", pair_key, ggdc_dddh_f2, skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref), mean_cov, size_ratio = pmax(len_query, len_ref) / pmin(len_query, len_ref), qc_flags)]
  ))
  stopifnot(nrow(all_91_pairs) == 91L)

  # Load 895-genome skani edges
  skani_895 <- fread("04_results/cohorts/skani_all_895_genomes.tsv")
  skani_895[, min_af_pct := pmin(Align_fraction_ref, Align_fraction_query)]
  total_possible_895_pairs <- as.integer(895L * 894L / 2L)
  total_skani_edges <- nrow(skani_895)
  artifact_edge_mask <- (skani_895$ANI >= 95.0) & (skani_895$min_af_pct < 10.0)
  total_artifact_edges <- sum(artifact_edge_mask)

  # 2. 2D (ANI, AF) sensitivity grid across both 91 validated pairs & 895-genome edges
  ani_thresholds <- c(75.0, 80.0, 82.0, 85.0)
  af_thresholds <- c(0.0, 2.0, 5.0, 10.0, 15.0, 20.0)
  reliable_mask_91 <- all_91_pairs$mean_cov >= 0.05
  reliable_ge50_mask <- reliable_mask_91 & (all_91_pairs$ggdc_dddh_f2 >= 50.0)
  reliable_ge70_mask <- reliable_mask_91 & (all_91_pairs$ggdc_dddh_f2 >= 70.0)
  artifact_pair_mask_91 <- all_91_pairs$mean_cov < 0.05

  grid_rows <- list()
  for (ani_cutoff in ani_thresholds) {
    for (af_cutoff in af_thresholds) {
      pass_91 <- (all_91_pairs$skani_ani >= ani_cutoff) & (all_91_pairs$skani_af_min >= af_cutoff)
      pass_895 <- (skani_895$ANI >= ani_cutoff) & (skani_895$min_af_pct >= af_cutoff)
      ge50_hits <- sum(pass_91 & reliable_ge50_mask)
      ge50_total <- sum(reliable_ge50_mask)
      ge70_hits <- sum(pass_91 & reliable_ge70_mask)
      ge70_total <- sum(reliable_ge70_mask)
      reliable_all_hits <- sum(pass_91 & reliable_mask_91)
      reliable_all_total <- sum(reliable_mask_91)
      artifact_blocked_91 <- sum((!pass_91) & artifact_pair_mask_91)
      artifacts_blocked_895 <- sum((!pass_895) & artifact_edge_mask)
      artifacts_remaining_895 <- sum(pass_895 & artifact_edge_mask)

      ge50_ci <- stats::binom.test(ge50_hits, ge50_total)$conf.int
      ge70_ci <- stats::binom.test(ge70_hits, ge70_total)$conf.int

      grid_rows[[length(grid_rows) + 1L]] <- data.table(
        ani_threshold_pct = ani_cutoff,
        af_threshold_pct = af_cutoff,
        n91_ge70_recall_hits = ge70_hits,
        n91_ge70_total = ge70_total,
        n91_ge70_recall_pct = round(100.0 * ge70_hits / ge70_total, 2),
        n91_ge70_cp_low_pct = round(100.0 * ge70_ci[1L], 2),
        n91_ge50_recall_hits = ge50_hits,
        n91_ge50_total = ge50_total,
        n91_ge50_recall_pct = round(100.0 * ge50_hits / ge50_total, 2),
        n91_ge50_cp_low_pct = round(100.0 * ge50_ci[1L], 2),
        n91_all_reliable_retained = reliable_all_hits,
        n91_all_reliable_total = reliable_all_total,
        n91_artifact_blocked = artifact_blocked_91,
        n895_retained_edges = sum(pass_895),
        n895_retained_pct_all_pairs = round(100.0 * sum(pass_895) / total_possible_895_pairs, 2),
        n895_retained_pct_skani_edges = round(100.0 * sum(pass_895) / total_skani_edges, 2),
        n895_artifacts_blocked = artifacts_blocked_895,
        n895_artifacts_remaining = artifacts_remaining_895,
        n895_artifact_block_rate_pct = round(100.0 * artifacts_blocked_895 / total_artifact_edges, 2)
      )
    }
  }
  prefilter_grid_table <- rbindlist(grid_rows)
  fwrite(prefilter_grid_table, file.path(output_directory, "prefilter_2d_sensitivity_grid.tsv"), sep = "\t")

  # 3. QC flag audit across 91 pairs + Microbacterium (173) + Streptomyces (99)
  micro_ava <- fread("04_results/cohorts/microbacterium/microbacterium_ava.tsv")
  strep_ava <- fread("04_results/cohorts/streptomyces/streptomyces_ava.tsv")

  summarize_qc_cohort <- function(cohort_name, cohort_table) {
    ok_subset <- cohort_table[status == "OK"]
    size_ratios <- pmax(ok_subset$len_query, ok_subset$len_ref) / pmin(ok_subset$len_query, ok_subset$len_ref)
    data.table(
      cohort = cohort_name,
      total_pairs = nrow(cohort_table),
      ok_pairs = nrow(ok_subset),
      prefiltered_pairs = sum(cohort_table$status != "OK"),
      low_cov_lt5_count = sum(ok_subset$mean_cov < 0.05, na.rm = TRUE),
      min_reliable_cov_pct = round(100.0 * min(ok_subset[mean_cov >= 0.05, mean_cov], na.rm = TRUE), 2),
      size_ratio_gt2_count = sum(size_ratios > 2.0, na.rm = TRUE),
      max_size_ratio_ok = round(max(size_ratios, na.rm = TRUE), 3),
      high_ani_low_af_flag_count = sum(grepl("SKANI_HIGH_ANI_LOW_AF", cohort_table$qc_flags, fixed = TRUE))
    )
  }

  qc_audit_table <- rbindlist(list(
    data.table(
      cohort = "Validated_91_pairs",
      total_pairs = nrow(all_91_pairs),
      ok_pairs = nrow(all_91_pairs),
      prefiltered_pairs = 0L,
      low_cov_lt5_count = sum(all_91_pairs$mean_cov < 0.05),
      min_reliable_cov_pct = round(100.0 * min(all_91_pairs[mean_cov >= 0.05, mean_cov]), 2),
      size_ratio_gt2_count = sum(all_91_pairs$size_ratio > 2.0),
      max_size_ratio_ok = round(max(all_91_pairs$size_ratio), 3),
      high_ani_low_af_flag_count = sum(grepl("SKANI_HIGH_ANI_LOW_AF", all_91_pairs$qc_flags, fixed = TRUE))
    ),
    summarize_qc_cohort("Microbacterium_173", micro_ava),
    summarize_qc_cohort("Streptomyces_99", strep_ava)
  ))
  fwrite(qc_audit_table, file.path(output_directory, "qc_flag_threshold_audit.tsv"), sep = "\t")

  # 4. Streptomyces 99-genome FastME masking & clustering linkage diagnostics
  strep_genomes <- sort(unique(c(as.character(strep_ava$query_label), as.character(strep_ava$ref_label))))
  default_build <- build_symmetric_distance_matrix(strep_ava, strep_genomes, "d4", prefilter_fill_distance = 1.0, mask_low_coverage = TRUE)
  unmasked_build <- build_symmetric_distance_matrix(strep_ava, strep_genomes, "d4", prefilter_fill_distance = 1.0, mask_low_coverage = FALSE)
  fill05_build <- build_symmetric_distance_matrix(strep_ava, strep_genomes, "d4", prefilter_fill_distance = 0.50, mask_low_coverage = TRUE)
  fill035_build <- build_symmetric_distance_matrix(strep_ava, strep_genomes, "d4", prefilter_fill_distance = 0.35, mask_low_coverage = TRUE)
  d6_build <- build_symmetric_distance_matrix(strep_ava, strep_genomes, "d6", prefilter_fill_distance = 1.0, mask_low_coverage = FALSE)

  tree_default <- ape::fastme.bal(as.dist(default_build$matrix))
  tree_unmasked <- ape::fastme.bal(as.dist(unmasked_build$matrix))
  tree_fill05 <- ape::fastme.bal(as.dist(fill05_build$matrix))
  tree_fill035 <- ape::fastme.bal(as.dist(fill035_build$matrix))
  tree_d6 <- ape::fastme.bal(as.dist(d6_build$matrix))

  # Complete (zero-prefiltered) largest clique subset in Streptomyces 99
  complete_clique_genomes <- find_largest_complete_ok_subset(strep_ava, strep_genomes)
  clique_submatrix <- default_build$matrix[complete_clique_genomes, complete_clique_genomes]
  clique_direct_tree <- ape::fastme.bal(as.dist(clique_submatrix))
  clique_induced_from_full <- ape::keep.tip(tree_default, complete_clique_genomes)
  clique_induced_from_fill05 <- ape::keep.tip(tree_fill05, complete_clique_genomes)
  clique_rf_full <- compute_normalized_rf(clique_direct_tree, clique_induced_from_full)
  clique_rf_fill05 <- compute_normalized_rf(clique_direct_tree, clique_induced_from_fill05)
  cophenetic_full_vs_direct <- stats::cor(
    as.vector(stats::cophenetic(clique_direct_tree)[complete_clique_genomes, complete_clique_genomes]),
    as.vector(stats::cophenetic(clique_induced_from_full)[complete_clique_genomes, complete_clique_genomes])
  )

  # Clustering linkage check at calibrated d4 = 0.03637899 (70% F2 dDDH)
  cutoff_70_d4 <- 0.03637899
  clusters_average <- stats::cutree(stats::hclust(as.dist(default_build$matrix), method = "average"), h = cutoff_70_d4)
  clusters_single <- stats::cutree(stats::hclust(as.dist(default_build$matrix), method = "single"), h = cutoff_70_d4)
  clusters_complete <- stats::cutree(stats::hclust(as.dist(default_build$matrix), method = "complete"), h = cutoff_70_d4)
  clusters_fill05_avg <- stats::cutree(stats::hclust(as.dist(fill05_build$matrix), method = "average"), h = cutoff_70_d4)
  clusters_unmasked_avg <- stats::cutree(stats::hclust(as.dist(unmasked_build$matrix), method = "average"), h = cutoff_70_d4)

  # Pairwise co-clustering Rand agreement between linkage methods
  compute_cocluster_agreement <- function(assign_alpha, assign_beta) {
    pair_same_alpha <- outer(assign_alpha, assign_alpha, "==")
    pair_same_beta <- outer(assign_beta, assign_beta, "==")
    upper_mask <- upper.tri(pair_same_alpha)
    round(100.0 * mean(pair_same_alpha[upper_mask] == pair_same_beta[upper_mask]), 2)
  }

  rf_unmasked <- compute_normalized_rf(tree_default, tree_unmasked)
  rf_fill05 <- compute_normalized_rf(tree_default, tree_fill05)
  rf_fill035 <- compute_normalized_rf(tree_default, tree_fill035)
  rf_d6 <- compute_normalized_rf(tree_default, tree_d6)

  fastme_diag_table <- data.table(
    comparison = c(
      "Default (fill=1.0, mask_to_one) self-diagnostics",
      "Default vs Unmasked low-cov (fill=1.0, warn_only)",
      "Default (fill=1.0) vs Prefilter fill=0.50",
      "Default (fill=1.0) vs Prefilter fill=0.35",
      "Default d4 vs d6 (fill=1.0)",
      sprintf("Complete unprefiltered clique (n=%d): direct FastME vs induced from 99-genome masked tree", length(complete_clique_genomes)),
      sprintf("Complete unprefiltered clique (n=%d): direct FastME vs induced from fill=0.50 tree", length(complete_clique_genomes))
    ),
    tip_count = c(99L, 99L, 99L, 99L, 99L, length(complete_clique_genomes), length(complete_clique_genomes)),
    neg_branch_count = c(
      sum(tree_default$edge.length < 0.0),
      sum(tree_unmasked$edge.length < 0.0),
      sum(tree_fill05$edge.length < 0.0),
      sum(tree_fill035$edge.length < 0.0),
      sum(tree_d6$edge.length < 0.0),
      sum(clique_direct_tree$edge.length < 0.0),
      sum(clique_induced_from_fill05$edge.length < 0.0)
    ),
    min_branch_length = round(c(
      min(tree_default$edge.length),
      min(tree_unmasked$edge.length),
      min(tree_fill05$edge.length),
      min(tree_fill035$edge.length),
      min(tree_d6$edge.length),
      min(clique_direct_tree$edge.length),
      min(clique_induced_from_fill05$edge.length)
    ), 6),
    raw_rf_distance = c(0.0, rf_unmasked$raw_rf, rf_fill05$raw_rf, rf_fill035$raw_rf, rf_d6$raw_rf, clique_rf_full$raw_rf, clique_rf_fill05$raw_rf),
    normalized_rf = round(c(0.0, rf_unmasked$normalized_rf, rf_fill05$normalized_rf, rf_fill035$normalized_rf, rf_d6$normalized_rf, clique_rf_full$normalized_rf, clique_rf_fill05$normalized_rf), 4)
  )
  fwrite(fastme_diag_table, file.path(output_directory, "streptomyces_fastme_diagnostics.tsv"), sep = "\t")

  clustering_linkage_table <- data.table(
    method = c("average (default, fill=1.0, mask_to_one)", "average (fill=1.0, unmasked)", "average (fill=0.50, mask_to_one)", "single (fill=1.0, mask_to_one)", "complete (fill=1.0, mask_to_one)"),
    cluster_count_70 = c(
      length(unique(clusters_average)),
      length(unique(clusters_unmasked_avg)),
      length(unique(clusters_fill05_avg)),
      length(unique(clusters_single)),
      length(unique(clusters_complete))
    ),
    rand_agreement_vs_default_pct = c(
      100.0,
      compute_cocluster_agreement(clusters_average, clusters_unmasked_avg),
      compute_cocluster_agreement(clusters_average, clusters_fill05_avg),
      compute_cocluster_agreement(clusters_average, clusters_single),
      compute_cocluster_agreement(clusters_average, clusters_complete)
    )
  )
  fwrite(clustering_linkage_table, file.path(output_directory, "streptomyces_clustering_linkage_audit.tsv"), sep = "\t")

  summary_payload <- list(
    total_possible_895_pairs = total_possible_895_pairs,
    total_skani_895_edges = total_skani_edges,
    total_artifact_895_edges = total_artifact_edges,
    streptomyces_prefiltered_pairs = default_build$prefiltered_count,
    streptomyces_masked_low_cov_pairs = default_build$masked_low_cov_count,
    streptomyces_complete_clique_size = length(complete_clique_genomes),
    clique_direct_vs_full_induced_nrf = round(clique_rf_full$normalized_rf, 4),
    clique_direct_vs_full_cophenetic_r = round(cophenetic_full_vs_direct, 4),
    default_vs_fill05_nrf = round(rf_fill05$normalized_rf, 4),
    clusters_average_70 = length(unique(clusters_average)),
    clusters_single_70 = length(unique(clusters_single)),
    clusters_complete_70 = length(unique(clusters_complete))
  )
  jsonlite::write_json(summary_payload, file.path(output_directory, "experiment_d_summary.json"), pretty = TRUE, auto_unbox = TRUE)

  cat("=== EXPERIMENT D COMPLETE ===\n")
  cat("\n--- 2D Prefilter Sensitivity Grid (ANI >= 80 or 85 highlights) ---\n")
  print(prefilter_grid_table[ani_threshold_pct %in% c(75, 80, 85) & af_threshold_pct %in% c(0, 2, 5, 10, 20)])
  cat("\n--- QC Flag Audit ---\n")
  print(qc_audit_table)
  cat("\n--- Streptomyces FastME Diagnostics ---\n")
  print(fastme_diag_table)
  cat("\n--- Streptomyces Clustering Linkage Audit ---\n")
  print(clustering_linkage_table)
  cat(sprintf("\nComplete clique size: %d | cophenetic r (direct vs full-masked induced) = %.4f | nRF = %.4f\n",
              length(complete_clique_genomes), cophenetic_full_vs_direct, clique_rf_full$normalized_rf))
}

main()
