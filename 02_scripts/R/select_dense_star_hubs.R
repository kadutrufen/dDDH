#!/usr/bin/env Rscript
# select_dense_star_hubs.R — Select 3-5 high-density star-hub query assemblies from a large
# skani all-vs-all scan so minimal GGDC 3.0 web uploads cover missing 70%-98% dDDH (97.5%-99.8% ANI),
# species-boundary S2 (93%-97.5% ANI), and intra-genus S3 (84%-93% ANI) pairs across diverse clades.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
})

option_list <- list(
  make_option("--genome-dir", type = "character", default = "01_data/bacterial_genomes",
              help = "Directory of genome FASTA files [default: %default]"),
  make_option("--skani-tsv", type = "character", default = "04_results/benchmark_selection_v2/skani_all_genomes_v2.tsv",
              help = "Path to skani triangle edge TSV [default: %default]"),
  make_option("--run-skani", action = "store_true", default = FALSE,
              help = "Execute skani triangle even if --skani-tsv already exists"),
  make_option("--skani-bin", type = "character", default = "skani",
              help = "Path or command name for skani [default: %default]"),
  make_option("--threads", type = "integer", default = 20L,
              help = "Threads for skani triangle [default: %default]"),
  make_option("--exclude-filled-tsv", type = "character", default = NULL,
              help = "Optional TSV of already-completed GGDC pairs to exclude from new hub selection"),
  make_option("--num-hubs", type = "integer", default = 4L,
              help = "Target number of high-density star hubs to select [default: %default]"),
  make_option("--max-refs-per-hub", type = "integer", default = 12L,
              help = "Maximum references attached per hub job (<= 75 GGDC web limit) [default: %default]"),
  make_option("--min-af", type = "double", default = 15.0,
              help = "Minimum symmetric skani aligned fraction (%) to avoid mobile-element artifacts [default: %default]"),
  make_option("--seed", type = "integer", default = 20261207L,
              help = "Deterministic RNG seed [default: %default]"),
  make_option("--out-manifest", type = "character", default = "01_data/ggdc_benchmark/milestone2_dense_hubs_manifest.tsv",
              help = "Output manifest TSV path [default: %default]"),
  make_option("--out-summary-json", type = "character", default = "04_results/benchmark_selection_v2/dense_star_hubs_summary.json",
              help = "Output inventory + hub-selection JSON summary path [default: %default]")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
set.seed(cli_options$seed)

if (!dir.exists(cli_options$`genome-dir`)) {
  stop(sprintf("--genome-dir does not exist: %s", cli_options$`genome-dir`))
}
if (cli_options$`num-hubs` < 1L) {
  stop("--num-hubs must be >= 1.")
}
if (cli_options$`max-refs-per-hub` < 1L || cli_options$`max-refs-per-hub` > 75L) {
  stop("--max-refs-per-hub must be between 1 and 75.")
}

strip_fasta_extension <- function(input_paths) {
  base_names <- basename(trimws(as.character(input_paths)))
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

fasta_paths <- sort(list.files(
  cli_options$`genome-dir`,
  pattern = "\\.(fa|fna|fasta|fas)(\\.gz)?$",
  full.names = TRUE,
  ignore.case = TRUE
))
genome_count <- length(fasta_paths)
if (genome_count < 2L) {
  stop(sprintf("Need >= 2 FASTA files in %s; found %d.", cli_options$`genome-dir`, genome_count))
}

fasta_basenames <- basename(fasta_paths)
fasta_sizes <- as.numeric(file.info(fasta_paths)$size)
path_lookup <- setNames(fasta_paths, fasta_basenames)
size_lookup <- setNames(fasta_sizes, fasta_basenames)

is_ncbi_assembly <- grepl("^(GCA|GCF)_", fasta_basenames)
is_ant_isolate <- grepl("^ANT-", fasta_basenames)
is_p_isolate <- grepl("^P[0-9]", fasta_basenames)
is_uv_isolate <- grepl("(^|[-_])UV", fasta_basenames)

skani_tsv_path <- cli_options$`skani-tsv`
if (isTRUE(cli_options$`run-skani`) || !file.exists(skani_tsv_path)) {
  dir.create(dirname(skani_tsv_path), recursive = TRUE, showWarnings = FALSE)
  list_file <- tempfile(pattern = "skani_hub_genomes_", fileext = ".txt")
  on.exit(unlink(list_file), add = TRUE)
  writeLines(fasta_paths, list_file)
  skani_log <- file.path(dirname(skani_tsv_path), "skani_triangle_v2.log")
  skani_exit <- system2(
    cli_options$`skani-bin`,
    args = c(
      "triangle",
      "-l", list_file,
      "-E",
      "-s", "70.0",
      "--min-af", "0",
      "-t", as.character(cli_options$threads),
      "-o", skani_tsv_path
    ),
    stdout = skani_log,
    stderr = skani_log
  )
  if (skani_exit != 0L || !file.exists(skani_tsv_path)) {
    stop(sprintf("skani triangle failed with exit code %d (see %s)", skani_exit, skani_log))
  }
}

raw_skani_table <- fread(skani_tsv_path, sep = "\t")
if (nrow(raw_skani_table) == 0L) {
  stop(sprintf("skani output contains 0 edges: %s", skani_tsv_path))
}

raw_skani_table[, `:=`(
  ref_file = basename(as.character(Ref_file)),
  query_file = basename(as.character(Query_file)),
  ani_percent = as.numeric(ANI),
  af_min = pmin(as.numeric(Align_fraction_ref), as.numeric(Align_fraction_query))
)]

edge_table <- raw_skani_table[ref_file != query_file &
                                ref_file %in% fasta_basenames &
                                query_file %in% fasta_basenames]
edge_table[, `:=`(
  file_first = pmin(ref_file, query_file),
  file_second = pmax(ref_file, query_file),
  pair_key = build_canonical_pair_key(ref_file, query_file)
)]
setorder(edge_table, pair_key, -ani_percent, -af_min)
edge_table <- unique(edge_table, by = "pair_key")

excluded_keys <- character(0)
if (!is.null(cli_options$`exclude-filled-tsv`) && nzchar(trimws(cli_options$`exclude-filled-tsv`))) {
  if (!file.exists(cli_options$`exclude-filled-tsv`)) {
    stop(sprintf("--exclude-filled-tsv file not found: %s", cli_options$`exclude-filled-tsv`))
  }
  filled_table <- fread(cli_options$`exclude-filled-tsv`)
  query_column <- if ("query_fasta" %in% names(filled_table)) "query_fasta" else "fasta_a"
  reference_column <- if ("ref_fasta" %in% names(filled_table)) "ref_fasta" else "fasta_b"
  if ("ggdc_d4" %in% names(filled_table)) {
    filled_table <- filled_table[is.finite(ggdc_d4)]
  }
  if (nrow(filled_table) > 0L) {
    excluded_keys <- build_canonical_pair_key(filled_table[[query_column]], filled_table[[reference_column]])
  }
}

edge_table[, stratum := fifelse(
  ani_percent >= 97.5 & ani_percent < 99.90 & af_min >= cli_options$`min-af`,
  "S1_upper_75_98_dddh",
  fifelse(
    ani_percent >= 93.0 & ani_percent < 97.5 & af_min >= cli_options$`min-af`,
    "S2_species_boundary",
    fifelse(
      ani_percent >= 84.0 & ani_percent < 93.0 & af_min >= cli_options$`min-af`,
      "S3_intragenus_distinct",
      "OUTSIDE_TARGET"
    )
  )
)]

candidate_edges <- edge_table[stratum != "OUTSIDE_TARGET" & !(pair_key %in% excluded_keys)]
candidate_edges[, ani_bin := paste0(stratum, "_b", floor((ani_percent - 84.0) / 0.75))]

inventory_counts <- list(
  total_genomes = genome_count,
  ncbi_genomes = sum(is_ncbi_assembly),
  lab_isolate_genomes = sum(!is_ncbi_assembly),
  lab_prefix_counts = list(
    ant_prefixed = sum(is_ant_isolate),
    p_prefixed = sum(is_p_isolate),
    uv_tagged = sum(is_uv_isolate)
  ),
  skani_total_edges_s70 = nrow(edge_table),
  available_s1_upper_75_98_pairs = nrow(candidate_edges[stratum == "S1_upper_75_98_dddh"]),
  available_s2_species_boundary_pairs = nrow(candidate_edges[stratum == "S2_species_boundary"]),
  available_s3_intragenus_distinct_pairs = nrow(candidate_edges[stratum == "S3_intragenus_distinct"]),
  excluded_completed_pairs = length(unique(excluded_keys))
)

if (nrow(candidate_edges) == 0L) {
  stop("Zero candidate edges match target ANI/AF strata after exclusions.")
}

# Build symmetric incidence lookup for fast candidate hub scoring
directed_forward <- candidate_edges[, .(
  hub_file = file_first,
  ref_file = file_second,
  pair_key,
  ani_percent,
  af_min,
  stratum,
  ani_bin
)]
directed_reverse <- candidate_edges[, .(
  hub_file = file_second,
  ref_file = file_first,
  pair_key,
  ani_percent,
  af_min,
  stratum,
  ani_bin
)]
all_incident <- rbind(directed_forward, directed_reverse)

max_references <- cli_options$`max-refs-per-hub`
target_s1_quota <- max(1L, as.integer(round(0.45 * max_references)))
target_s2_quota <- max(1L, as.integer(round(0.40 * max_references)))
target_s3_quota <- max(1L, max_references - target_s1_quota - target_s2_quota)

# Lookup for inter-hub ANI check (>= 95% ANI counts as same species complex)
full_ani_lookup <- edge_table[ani_percent >= 95.0, .(pair_key, ani_percent)]
same_species_pair_keys <- full_ani_lookup$pair_key

pick_edges_for_stratum <- function(stratum_edges, quota_limit, global_covered_bins) {
  if (nrow(stratum_edges) == 0L || quota_limit <= 0L) {
    return(stratum_edges[0])
  }
  ordered_edges <- copy(stratum_edges)
  ordered_edges[, is_near_clone := ani_percent >= 99.85]
  ordered_edges[, bin_novelty := ifelse(ani_bin %in% global_covered_bins, 0L, 1L)]
  setorder(ordered_edges, -bin_novelty, is_near_clone, -af_min, -ani_percent, ref_file)

  chosen_indices <- integer(0)
  used_hub_bins <- character(0)
  near_clone_count <- 0L

  # Pass 1: maximize distinct fine ANI bins (uncovered bins first)
  for (row_index in seq_len(nrow(ordered_edges))) {
    if (length(chosen_indices) >= quota_limit) break
    candidate_bin <- ordered_edges$ani_bin[row_index]
    is_clone <- ordered_edges$is_near_clone[row_index]
    if (is_clone && near_clone_count >= 1L) next
    if (!(candidate_bin %in% used_hub_bins)) {
      chosen_indices <- c(chosen_indices, row_index)
      used_hub_bins <- c(used_hub_bins, candidate_bin)
      if (is_clone) near_clone_count <- near_clone_count + 1L
    }
  }

  # Pass 2: fill remaining quota if distinct bins < quota_limit
  if (length(chosen_indices) < quota_limit) {
    for (row_index in seq_len(nrow(ordered_edges))) {
      if (length(chosen_indices) >= quota_limit) break
      if (row_index %in% chosen_indices) next
      is_clone <- ordered_edges$is_near_clone[row_index]
      if (is_clone && near_clone_count >= 1L) next
      chosen_indices <- c(chosen_indices, row_index)
      if (is_clone) near_clone_count <- near_clone_count + 1L
    }
  }

  ordered_edges[chosen_indices, .(hub_file, ref_file, pair_key, ani_percent, af_min, stratum, ani_bin)]
}

select_hub_bundle <- function(hub_edges, max_refs_allowed, global_covered_bins) {
  s1_edges <- hub_edges[stratum == "S1_upper_75_98_dddh"]
  s2_edges <- hub_edges[stratum == "S2_species_boundary"]
  s3_edges <- hub_edges[stratum == "S3_intragenus_distinct"]

  chosen_s1 <- pick_edges_for_stratum(s1_edges, target_s1_quota, global_covered_bins)
  chosen_s2 <- pick_edges_for_stratum(s2_edges, target_s2_quota, global_covered_bins)
  chosen_s3 <- pick_edges_for_stratum(s3_edges, target_s3_quota, global_covered_bins)

  combined_bundle <- rbind(chosen_s1, chosen_s2, chosen_s3)
  if (nrow(combined_bundle) < max_refs_allowed) {
    remaining_edges <- hub_edges[!(pair_key %in% combined_bundle$pair_key)]
    if (nrow(remaining_edges) > 0L) {
      remaining_slots <- max_refs_allowed - nrow(combined_bundle)
      # Prioritize extra S2 then S1 then S3 edges
      remaining_s2_s1 <- remaining_edges[stratum %in% c("S2_species_boundary", "S1_upper_75_98_dddh")]
      extra_top <- pick_edges_for_stratum(remaining_s2_s1, remaining_slots, c(global_covered_bins, combined_bundle$ani_bin))
      combined_bundle <- rbind(combined_bundle, extra_top)
      if (nrow(combined_bundle) < max_refs_allowed) {
        still_left <- remaining_edges[!(pair_key %in% combined_bundle$pair_key)]
        still_slots <- max_refs_allowed - nrow(combined_bundle)
        extra_rest <- pick_edges_for_stratum(still_left, still_slots, c(global_covered_bins, combined_bundle$ani_bin))
        combined_bundle <- rbind(combined_bundle, extra_rest)
      }
    }
  }
  combined_bundle
}

candidate_hub_names <- sort(unique(all_incident$hub_file))
covered_pair_keys <- character(0)
covered_bins <- character(0)
selected_hub_files <- character(0)
selected_bundles <- list()

for (hub_step in seq_len(cli_options$`num-hubs`)) {
  best_hub_name <- NULL
  best_bundle <- NULL
  best_score <- -Inf
  best_size_bytes <- Inf

  remaining_incident <- all_incident[!(pair_key %in% covered_pair_keys) & !(hub_file %in% selected_hub_files)]
  if (nrow(remaining_incident) == 0L) break

  hub_degree_table <- remaining_incident[, .N, by = hub_file]
  active_candidates <- hub_degree_table$hub_file

  for (candidate_hub in active_candidates) {
    hub_edges <- remaining_incident[hub_file == candidate_hub]
    bundle_table <- select_hub_bundle(hub_edges, max_references, covered_bins)
    if (nrow(bundle_table) == 0L) next

    bundle_bins_s1 <- unique(bundle_table[stratum == "S1_upper_75_98_dddh"]$ani_bin)
    bundle_bins_s2 <- unique(bundle_table[stratum == "S2_species_boundary"]$ani_bin)
    bundle_bins_s3 <- unique(bundle_table[stratum == "S3_intragenus_distinct"]$ani_bin)

    new_s1_bins <- sum(!(bundle_bins_s1 %in% covered_bins))
    new_s2_bins <- sum(!(bundle_bins_s2 %in% covered_bins))
    new_s3_bins <- sum(!(bundle_bins_s3 %in% covered_bins))

    s1_count <- sum(bundle_table$stratum == "S1_upper_75_98_dddh")
    s2_count <- sum(bundle_table$stratum == "S2_species_boundary")
    s3_count <- sum(bundle_table$stratum == "S3_intragenus_distinct")
    both_upper_bonus <- if (s1_count >= 2L && s2_count >= 2L) 4.0 else 0.0

    same_complex_penalty <- 0.0
    if (length(selected_hub_files) > 0L) {
      hub_pair_keys <- build_canonical_pair_key(rep(candidate_hub, length(selected_hub_files)), selected_hub_files)
      if (any(hub_pair_keys %in% same_species_pair_keys)) {
        same_complex_penalty <- 12.0
      }
    }

    candidate_score <- 3.5 * new_s1_bins +
      3.5 * new_s2_bins +
      1.5 * new_s3_bins +
      1.2 * s1_count +
      1.2 * s2_count +
      0.5 * s3_count +
      both_upper_bonus -
      same_complex_penalty

    candidate_size <- size_lookup[[candidate_hub]]
    if (candidate_score > best_score ||
        (candidate_score == best_score && candidate_size < best_size_bytes)) {
      best_score <- candidate_score
      best_hub_name <- candidate_hub
      best_bundle <- bundle_table
      best_size_bytes <- candidate_size
    }
  }

  if (is.null(best_hub_name) || is.null(best_bundle)) break

  best_bundle[, hub_id := sprintf("hub_%02d", hub_step)]
  selected_bundles[[hub_step]] <- best_bundle
  selected_hub_files <- c(selected_hub_files, best_hub_name)
  covered_pair_keys <- unique(c(covered_pair_keys, best_bundle$pair_key))
  covered_bins <- unique(c(covered_bins, best_bundle$ani_bin))
}

if (length(selected_bundles) == 0L) {
  stop("Failed selecting any dense star hubs from candidate edges.")
}

selected_all <- rbindlist(selected_bundles, use.names = TRUE)
manifest_output <- selected_all[, .(
  fasta_a = as.character(path_lookup[hub_file]),
  fasta_b = as.character(path_lookup[ref_file]),
  hub_id = hub_id,
  stratum = stratum,
  skani_ani = round(ani_percent, 4),
  skani_af_min = round(af_min, 4)
)]

dir.create(dirname(cli_options$`out-manifest`), recursive = TRUE, showWarnings = FALSE)
fwrite(manifest_output, cli_options$`out-manifest`, sep = "\t", quote = FALSE)

hub_summaries <- lapply(seq_along(selected_bundles), function(hub_index) {
  bundle_item <- selected_bundles[[hub_index]]
  list(
    hub_id = sprintf("hub_%02d", hub_index),
    query_fasta = as.character(path_lookup[bundle_item$hub_file[1L]]),
    n_references = nrow(bundle_item),
    s1_upper_count = sum(bundle_item$stratum == "S1_upper_75_98_dddh"),
    s2_boundary_count = sum(bundle_item$stratum == "S2_species_boundary"),
    s3_distinct_count = sum(bundle_item$stratum == "S3_intragenus_distinct"),
    ani_min = round(min(bundle_item$ani_percent), 2),
    ani_max = round(max(bundle_item$ani_percent), 2),
    af_min = round(min(bundle_item$af_min), 2)
  )
})

summary_payload <- list(
  inventory = inventory_counts,
  selection_parameters = list(
    num_hubs_requested = cli_options$`num-hubs`,
    num_hubs_selected = length(selected_bundles),
    max_refs_per_hub = max_references,
    min_af = cli_options$`min-af`
  ),
  selected_summary = list(
    total_pairs = nrow(manifest_output),
    unique_genomes = length(unique(c(manifest_output$fasta_a, manifest_output$fasta_b))),
    s1_upper_75_98_dddh = sum(manifest_output$stratum == "S1_upper_75_98_dddh"),
    s2_species_boundary = sum(manifest_output$stratum == "S2_species_boundary"),
    s3_intragenus_distinct = sum(manifest_output$stratum == "S3_intragenus_distinct"),
    ani_range = c(min(manifest_output$skani_ani), max(manifest_output$skani_ani)),
    af_min_range = c(min(manifest_output$skani_af_min), max(manifest_output$skani_af_min))
  ),
  hubs = hub_summaries
)

dir.create(dirname(cli_options$`out-summary-json`), recursive = TRUE, showWarnings = FALSE)
write_json(summary_payload, cli_options$`out-summary-json`, auto_unbox = TRUE, pretty = TRUE)

cat(sprintf(
  "[select_dense_star_hubs.R] Genome inventory: %d total (%d NCBI, %d lab isolates)\n",
  inventory_counts$total_genomes, inventory_counts$ncbi_genomes, inventory_counts$lab_isolate_genomes
))
cat(sprintf(
  "[select_dense_star_hubs.R] Selected %d star hubs covering %d pairs across %d unique genomes -> %s\n",
  length(selected_bundles), nrow(manifest_output), summary_payload$selected_summary$unique_genomes, cli_options$`out-manifest`
))
cat(sprintf(
  "[select_dense_star_hubs.R] Strata: S1_upper(97.5-99.9)=%d | S2_boundary(93-97.5)=%d | S3_intragenus(84-93)=%d | ANI=[%.2f%%, %.2f%%]\n",
  summary_payload$selected_summary$s1_upper_75_98_dddh,
  summary_payload$selected_summary$s2_species_boundary,
  summary_payload$selected_summary$s3_intragenus_distinct,
  summary_payload$selected_summary$ani_range[1L],
  summary_payload$selected_summary$ani_range[2L]
))
