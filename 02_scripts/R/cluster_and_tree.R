#!/usr/bin/env Rscript
# cluster_and_tree.R — Build symmetric GBDP distance matrix, FastME Balanced Minimum
# Evolution phylogeny (ape::fastme.bal), and distance/dDDH threshold clusters.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(ape)
})

option_list <- list(
  make_option("--tsv", type = "character", default = NULL,
              help = "Input all-vs-all TSV from dddh-core"),
  make_option("--metric", type = "character", default = "d4",
              help = "Distance column to cluster/build tree on: d4 (default) | d0 | d6"),
  make_option("--d4-cutoff", type = "double", default = 0.05,
              help = "Distance threshold for hierarchical clustering [default: %default]"),
  make_option("--linkage", type = "character", default = "average",
              help = "hclust linkage method: single | average | complete [default: %default]"),
  make_option("--prefilter-fill-dist", type = "double", default = NA_real_,
              help = "Optional fallback distance (e.g. 1.0) for PREFILTERED_* NA entries"),
  make_option("--min-mean-cov", type = "double", default = 0.05,
              help = "Mean genome coverage threshold below which d4 pairs are treated as unreliable [default: %default]"),
  make_option("--low-cov-d4-action", type = "character", default = NULL,
              help = "Handling of low-coverage d4 pairs: mask_to_one (default when metric=d4) | warn_only | error"),
  make_option("--clamp-negative-branches", type = "logical", default = FALSE,
              help = "Clamp negative FastME branch lengths to 0.0 (TRUE/FALSE) [default: %default]"),
  make_option("--matrix-out", type = "character", default = NULL,
              help = "Optional symmetric matrix TSV output path"),
  make_option("--tree-out", type = "character", default = NULL,
              help = "Newick tree output path"),
  make_option("--clusters-out", type = "character", default = NULL,
              help = "Cluster assignment TSV output path")
)

raw_cli_args <- commandArgs(trailingOnly = TRUE)
normalized_cli_args <- character(0)
arg_cursor <- 1L
while (arg_cursor <= length(raw_cli_args)) {
  current_arg <- raw_cli_args[arg_cursor]
  if (current_arg == "--clamp-negative-branches") {
    next_is_flag <- (arg_cursor == length(raw_cli_args)) || startsWith(raw_cli_args[arg_cursor + 1L], "--")
    if (next_is_flag) {
      normalized_cli_args <- c(normalized_cli_args, "--clamp-negative-branches", "TRUE")
      arg_cursor <- arg_cursor + 1L
      next
    }
  }
  normalized_cli_args <- c(normalized_cli_args, current_arg)
  arg_cursor <- arg_cursor + 1L
}

cli_options <- parse_args(OptionParser(option_list = option_list), args = normalized_cli_args)
if (is.null(cli_options$tsv) || !file.exists(cli_options$tsv)) {
  stop("--tsv must point to an existing all-vs-all TSV file.")
}
if (!cli_options$metric %in% c("d0", "d4", "d6")) {
  stop("--metric must be one of d0, d4, d6.")
}
low_coverage_d4_action <- cli_options$`low-cov-d4-action`
if (is.null(low_coverage_d4_action) || !nzchar(trimws(low_coverage_d4_action))) {
  low_coverage_d4_action <- if (cli_options$metric == "d4") "mask_to_one" else "warn_only"
}
if (!low_coverage_d4_action %in% c("mask_to_one", "warn_only", "error")) {
  stop("--low-cov-d4-action must be one of: mask_to_one, warn_only, error.")
}
if (!is.finite(cli_options$`min-mean-cov`) || cli_options$`min-mean-cov` < 0.0 || cli_options$`min-mean-cov` > 1.0) {
  stop("--min-mean-cov must be within [0.0, 1.0].")
}

pair_table <- fread(cli_options$tsv)
genome_labels <- sort(unique(c(
  as.character(pair_table$query_label),
  as.character(pair_table$ref_label)
)))
genome_count <- length(genome_labels)
if (genome_count < 3L) {
  stop(sprintf("Need >= 3 unique genomes to infer a tree; found %d.", genome_count))
}

distance_matrix <- matrix(
  NA_real_,
  nrow = genome_count,
  ncol = genome_count,
  dimnames = list(genome_labels, genome_labels)
)
diag(distance_matrix) <- 0.0

distance_values <- as.numeric(pair_table[[cli_options$metric]])
for (row_index in seq_len(nrow(pair_table))) {
  query_name <- as.character(pair_table$query_label[row_index])
  reference_name <- as.character(pair_table$ref_label[row_index])
  pair_distance <- distance_values[row_index]
  distance_matrix[query_name, reference_name] <- pair_distance
  distance_matrix[reference_name, query_name] <- pair_distance
}

if (any(!is.finite(distance_matrix))) {
  if (is.finite(cli_options$`prefilter-fill-dist`)) {
    distance_matrix[!is.finite(distance_matrix)] <- cli_options$`prefilter-fill-dist`
  } else {
    stop("Distance matrix has missing/NA entries (e.g. prefiltered pairs); provide complete matrix or --prefilter-fill-dist 1.0.")
  }
}

low_coverage_pair_keys <- character(0)
if (cli_options$metric == "d4") {
  has_mean_coverage_column <- "mean_cov" %in% names(pair_table)
  has_qc_flags_column <- "qc_flags" %in% names(pair_table)
  mean_coverage_values <- if (has_mean_coverage_column) as.numeric(pair_table$mean_cov) else rep(NA_real_, nrow(pair_table))
  qc_flag_values <- if (has_qc_flags_column) as.character(pair_table$qc_flags) else rep("NONE", nrow(pair_table))
  row_status_values <- if ("status" %in% names(pair_table)) as.character(pair_table$status) else rep("OK", nrow(pair_table))

  for (row_index in seq_len(nrow(pair_table))) {
    query_name <- as.character(pair_table$query_label[row_index])
    reference_name <- as.character(pair_table$ref_label[row_index])
    if (query_name == reference_name) next
    if (!is.finite(distance_values[row_index])) next
    if (!is.na(row_status_values[row_index]) && row_status_values[row_index] != "OK") next

    is_low_mean_coverage <- is.finite(mean_coverage_values[row_index]) && mean_coverage_values[row_index] < cli_options$`min-mean-cov`
    has_low_coverage_flag <- !is.na(qc_flag_values[row_index]) && grepl("LOW_COVERAGE_D4_UNRELIABLE", qc_flag_values[row_index], fixed = TRUE)
    if (is_low_mean_coverage || has_low_coverage_flag) {
      ordered_pair_key <- if (query_name <= reference_name) {
        paste0(query_name, "\t", reference_name)
      } else {
        paste0(reference_name, "\t", query_name)
      }
      low_coverage_pair_keys <- c(low_coverage_pair_keys, ordered_pair_key)
      if (low_coverage_d4_action == "mask_to_one") {
        distance_matrix[query_name, reference_name] <- 1.0
        distance_matrix[reference_name, query_name] <- 1.0
      }
    }
  }
  unique_low_coverage_count <- length(unique(low_coverage_pair_keys))
  if (unique_low_coverage_count > 0L) {
    if (low_coverage_d4_action == "error") {
      stop(sprintf(
        "[cluster_and_tree.R] Aborting: %d low-coverage unordered pair(s) (mean_cov < %.4f or LOW_COVERAGE_D4_UNRELIABLE) encountered with --low-cov-d4-action=error.",
        unique_low_coverage_count,
        cli_options$`min-mean-cov`
      ))
    } else if (low_coverage_d4_action == "mask_to_one") {
      message(sprintf(
        "[cluster_and_tree.R] Masked %d low-coverage unordered d4 pair(s) to 1.0 in clustering/tree distance matrix (threshold --min-mean-cov=%.4f; raw TSV unaltered).",
        unique_low_coverage_count,
        cli_options$`min-mean-cov`
      ))
    } else {
      message(sprintf(
        "[cluster_and_tree.R] WARNING: %d low-coverage unordered d4 pair(s) (mean_cov < %.4f or LOW_COVERAGE_D4_UNRELIABLE) left unmasked (--low-cov-d4-action=warn_only).",
        unique_low_coverage_count,
        cli_options$`min-mean-cov`
      ))
    }
  }
}

if (!is.null(cli_options$`matrix-out`)) {
  dir.create(dirname(cli_options$`matrix-out`), recursive = TRUE, showWarnings = FALSE)
  matrix_table <- data.table(genome = rownames(distance_matrix), as.data.table(distance_matrix))
  fwrite(matrix_table, cli_options$`matrix-out`, sep = "\t")
}

dist_object <- as.dist(distance_matrix)
phylogeny_tree <- if (genome_count >= 4L) {
  ape::fastme.bal(dist_object)
} else {
  ape::nj(dist_object)
}

negative_branch_mask <- !is.na(phylogeny_tree$edge.length) & phylogeny_tree$edge.length < 0.0
if (any(negative_branch_mask)) {
  minimum_raw_branch <- min(phylogeny_tree$edge.length[negative_branch_mask])
  negative_branch_count <- sum(negative_branch_mask)
  tree_method_label <- if (genome_count >= 4L) "FastME-bal" else "NJ"
  if (isTRUE(cli_options$`clamp-negative-branches`)) {
    phylogeny_tree$edge.length[negative_branch_mask] <- 0.0
    message(sprintf(
      "[cluster_and_tree.R] WARNING: %s produced %d negative branch length(s) (min raw edge length = %.6g); clamped negative branch lengths to 0.0 (--clamp-negative-branches=TRUE).",
      tree_method_label,
      negative_branch_count,
      minimum_raw_branch
    ))
  } else {
    message(sprintf(
      "[cluster_and_tree.R] WARNING: %s produced %d negative branch length(s) (min raw edge length = %.6g). Pass --clamp-negative-branches TRUE if non-negative Newick branches are needed.",
      tree_method_label,
      negative_branch_count,
      minimum_raw_branch
    ))
  }
}

if (!is.null(cli_options$`tree-out`)) {
  dir.create(dirname(cli_options$`tree-out`), recursive = TRUE, showWarnings = FALSE)
  ape::write.tree(phylogeny_tree, file = cli_options$`tree-out`)
}

hierarchical_clustering <- hclust(dist_object, method = cli_options$linkage)
cluster_assignments <- cutree(hierarchical_clustering, h = cli_options$`d4-cutoff`)
cluster_table <- data.table(
  genome = names(cluster_assignments),
  cluster_id = as.integer(cluster_assignments),
  metric = cli_options$metric,
  cutoff = cli_options$`d4-cutoff`,
  linkage = cli_options$linkage
)
setorder(cluster_table, cluster_id, genome)

if (!is.null(cli_options$`clusters-out`)) {
  dir.create(dirname(cli_options$`clusters-out`), recursive = TRUE, showWarnings = FALSE)
  fwrite(cluster_table, cli_options$`clusters-out`, sep = "\t")
}

cat(sprintf(
  "[cluster_and_tree.R] Built %dx%d %s matrix, %s tree (%d tips), %d clusters at cutoff=%.4f\n",
  genome_count,
  genome_count,
  cli_options$metric,
  if (genome_count >= 4L) "FastME-bal" else "NJ",
  genome_count,
  length(unique(cluster_assignments)),
  cli_options$`d4-cutoff`
))
