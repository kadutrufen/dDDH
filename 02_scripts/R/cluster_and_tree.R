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
              help = "Optional fallback distance (e.g. 1.0) for PREFILTERED_BELOW_ANI_CUTOFF NA entries"),
  make_option("--matrix-out", type = "character", default = NULL,
              help = "Optional symmetric matrix TSV output path"),
  make_option("--tree-out", type = "character", default = NULL,
              help = "Newick tree output path"),
  make_option("--clusters-out", type = "character", default = NULL,
              help = "Cluster assignment TSV output path")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (is.null(cli_options$tsv) || !file.exists(cli_options$tsv)) {
  stop("--tsv must point to an existing all-vs-all TSV file.")
}
if (!cli_options$metric %in% c("d0", "d4", "d6")) {
  stop("--metric must be one of d0, d4, d6.")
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
  ref_name <- as.character(pair_table$ref_label[row_index])
  pair_distance <- distance_values[row_index]
  distance_matrix[query_name, ref_name] <- pair_distance
  distance_matrix[ref_name, query_name] <- pair_distance
}

if (any(!is.finite(distance_matrix))) {
  if (is.finite(cli_options$`prefilter-fill-dist`)) {
    distance_matrix[!is.finite(distance_matrix)] <- cli_options$`prefilter-fill-dist`
  } else {
    stop("Distance matrix has missing/NA entries (e.g. prefiltered pairs); provide complete matrix or --prefilter-fill-dist 1.0.")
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
