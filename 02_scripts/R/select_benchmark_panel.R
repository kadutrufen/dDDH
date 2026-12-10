#!/usr/bin/env Rscript
# select_benchmark_panel.R — Run skani inventory across a genome directory, summarize
# ANI/AF distributions and assembly QC stats, deterministically curate a stratified ~50-pair
# Milestone 2 benchmark panel minimizing unique FASTAs, and populate GGDC 3.0 templates.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
})

option_list <- list(
  make_option("--genome-dir", type = "character", default = "01_data/bacterial_genomes",
              help = "Directory of bacterial assembly FASTAs [default: %default]"),
  make_option("--supplement-genome-dir", type = "character", default = NULL,
              help = "Optional comma-separated supplemental FASTA directory(ies) merged non-destructively with --genome-dir"),
  make_option("--skani-tsv", type = "character", default = "04_results/benchmark_selection/skani_all_genomes.tsv",
              help = "Output/input path for raw skani triangle TSV [default: %default]"),
  make_option("--out-benchmark-dir", type = "character", default = "01_data/ggdc_benchmark",
              help = "Tracked benchmark directory for manifest, unique genome list, and GGDC template [default: %default]"),
  make_option("--out-results-dir", type = "character", default = "04_results/benchmark_selection",
              help = "Results directory for inventory and summary JSON [default: %default]"),
  make_option("--threads", type = "integer", default = 20L,
              help = "Threads for skani triangle [default: %default]"),
  make_option("--skani-bin", type = "character", default = "skani",
              help = "Path or binary name for skani [default: %default]"),
  make_option("--seed", type = "integer", default = 20261204L,
              help = "Deterministic RNG seed [default: %default]"),
  make_option("--skip-skani", action = "store_true", default = FALSE,
              help = "Reuse existing --skani-tsv instead of re-running skani triangle"),
  make_option("--local-baseline-tsv", type = "character", default = NULL,
              help = "If provided, skip selection and merge local baseline TSV with manifest to write milestone2_ggdc_template.tsv")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
set.seed(cli_options$seed)

benchmark_directory <- cli_options$`out-benchmark-dir`
results_directory <- cli_options$`out-results-dir`
dir.create(benchmark_directory, recursive = TRUE, showWarnings = FALSE)
dir.create(results_directory, recursive = TRUE, showWarnings = FALSE)

manifest_output_path <- file.path(benchmark_directory, "milestone2_benchmark_manifest.tsv")
template_output_path <- file.path(benchmark_directory, "milestone2_ggdc_template.tsv")
unique_genomes_path <- file.path(benchmark_directory, "milestone2_unique_genomes.txt")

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

if (!is.null(cli_options$`local-baseline-tsv`)) {
  baseline_path <- cli_options$`local-baseline-tsv`
  if (!file.exists(baseline_path)) {
    stop(sprintf("Missing --local-baseline-tsv file: %s", baseline_path))
  }
  if (!file.exists(manifest_output_path)) {
    stop(sprintf("Missing manifest file: %s", manifest_output_path))
  }
  manifest_table <- fread(manifest_output_path)
  baseline_table <- fread(baseline_path)
  manifest_table[, .pair_key := build_canonical_pair_key(fasta_a, fasta_b)]
  baseline_table[, .pair_key := build_canonical_pair_key(query_label, ref_label)]

  merged_template <- merge(
    manifest_table[, .(
      .pair_key,
      stratum,
      query_fasta = fasta_a,
      ref_fasta = fasta_b,
      panel_skani_ani = skani_ani,
      panel_skani_af_min = skani_af_min
    )],
    baseline_table[, .(
      .pair_key,
      pair_id,
      pair_label = paste0(query_label, "__vs__", ref_label),
      local_baseline_d0 = d0,
      local_baseline_d4 = d4,
      local_baseline_d6 = d6,
      local_delta_gc = delta_gc,
      local_mean_cov = mean_cov,
      local_hsp_len_sum = hsp_len_sum,
      local_qc_flags = qc_flags,
      local_skani_ani = skani_ani,
      local_skani_af_query = skani_af_query,
      local_skani_af_ref = skani_af_ref
    )],
    by = ".pair_key",
    all.x = TRUE,
    sort = FALSE
  )

  merged_template[, `:=`(
    ggdc_d0 = NA_real_,
    ggdc_dddh_f1 = NA_real_,
    ggdc_ci_low_f1 = NA_real_,
    ggdc_ci_high_f1 = NA_real_,
    ggdc_d4 = NA_real_,
    ggdc_dddh_f2 = NA_real_,
    ggdc_ci_low_f2 = NA_real_,
    ggdc_ci_high_f2 = NA_real_,
    ggdc_d6 = NA_real_,
    ggdc_dddh_f3 = NA_real_,
    ggdc_ci_low_f3 = NA_real_,
    ggdc_ci_high_f3 = NA_real_,
    ggdc_delta_gc = NA_real_
  )]
  merged_template[, .pair_key := NULL]
  setcolorder(merged_template, c(
    "pair_id", "pair_label", "stratum", "query_fasta", "ref_fasta",
    "panel_skani_ani", "panel_skani_af_min",
    "local_baseline_d0", "local_baseline_d4", "local_baseline_d6",
    "local_delta_gc", "local_mean_cov", "local_hsp_len_sum", "local_qc_flags",
    "local_skani_ani", "local_skani_af_query", "local_skani_af_ref",
    "ggdc_d0", "ggdc_dddh_f1", "ggdc_ci_low_f1", "ggdc_ci_high_f1",
    "ggdc_d4", "ggdc_dddh_f2", "ggdc_ci_low_f2", "ggdc_ci_high_f2",
    "ggdc_d6", "ggdc_dddh_f3", "ggdc_ci_low_f3", "ggdc_ci_high_f3",
    "ggdc_delta_gc"
  ))
  fwrite(merged_template, template_output_path, sep = "\t", na = "NA", quote = FALSE)
  cat(sprintf(
    "[select_benchmark_panel.R] Populated %d rows in %s\n",
    nrow(merged_template),
    template_output_path
  ))
  quit(save = "no", status = 0L)
}

compute_contig_n50 <- function(contig_lengths) {
  if (length(contig_lengths) == 0L) return(0)
  sorted_lengths <- sort(as.numeric(contig_lengths), decreasing = TRUE)
  total_bases <- sum(sorted_lengths)
  half_target <- total_bases / 2.0
  cumulative_bases <- cumsum(sorted_lengths)
  sorted_lengths[which(cumulative_bases >= half_target)[1L]]
}

inspect_fasta_assembly <- function(fasta_file_path) {
  raw_lines <- readLines(fasta_file_path, warn = FALSE)
  header_indices <- which(startsWith(raw_lines, ">"))
  contig_count <- length(header_indices)
  if (contig_count == 0L) {
    return(list(
      contig_count = 0L,
      assembly_size_bp = 0,
      contig_n50 = 0,
      longest_contig_bp = 0,
      first_contig_header = ""
    ))
  }
  first_header <- sub("^>", "", raw_lines[header_indices[1L]])
  first_header <- gsub("\t", " ", first_header, fixed = TRUE)

  line_char_counts <- nchar(raw_lines, type = "bytes")
  line_char_counts[header_indices] <- 0L
  block_ends <- c(header_indices[-1L] - 1L, length(raw_lines))
  contig_lengths <- vapply(
    seq_len(contig_count),
    function(header_position) {
      start_line <- header_indices[header_position] + 1L
      end_line <- block_ends[header_position]
      if (start_line > end_line) return(0)
      sum(line_char_counts[start_line:end_line])
    },
    numeric(1)
  )
  list(
    contig_count = contig_count,
    assembly_size_bp = sum(contig_lengths),
    contig_n50 = compute_contig_n50(contig_lengths),
    longest_contig_bp = max(contig_lengths),
    first_contig_header = substr(first_header, 1L, 140L)
  )
}

genome_directory <- sub("/+$", "", cli_options$`genome-dir`)
if (!dir.exists(genome_directory)) {
  stop(sprintf("--genome-dir directory does not exist: %s", genome_directory))
}

source_directories <- c(genome_directory)
if (!is.null(cli_options$`supplement-genome-dir`) && nzchar(trimws(cli_options$`supplement-genome-dir`))) {
  supplement_directories <- trimws(unlist(strsplit(cli_options$`supplement-genome-dir`, ",")))
  supplement_directories <- sub("/+$", "", supplement_directories[nzchar(supplement_directories)])
  missing_supplements <- supplement_directories[!dir.exists(supplement_directories)]
  if (length(missing_supplements) > 0L) {
    stop(sprintf("--supplement-genome-dir directory not found: %s", paste(missing_supplements, collapse = ", ")))
  }
  source_directories <- c(source_directories, supplement_directories)
}

discovered_paths <- character(0)
seen_basenames <- character(0)
for (source_directory in source_directories) {
  directory_fastas <- sort(list.files(
    source_directory,
    pattern = "\\.(fa|fna|fasta|fas)(\\.gz)?$",
    full.names = TRUE,
    ignore.case = TRUE
  ))
  for (candidate_fasta in directory_fastas) {
    candidate_basename <- basename(candidate_fasta)
    if (candidate_basename %in% seen_basenames) {
      message(sprintf(
        "[select_benchmark_panel.R] Skipping duplicate basename '%s' in %s (keeping earlier directory copy).",
        candidate_basename,
        source_directory
      ))
      next
    }
    seen_basenames <- c(seen_basenames, candidate_basename)
    discovered_paths <- c(discovered_paths, candidate_fasta)
  }
}

fasta_files <- discovered_paths
genome_count <- length(fasta_files)
if (genome_count < 2L) {
  stop(sprintf("Need at least 2 FASTA files across source directories (%s); found %d.",
               paste(source_directories, collapse = ", "), genome_count))
}
cat(sprintf(
  "[select_benchmark_panel.R] Discovered %d unique assemblies across %d source directory(ies): %s\n",
  genome_count,
  length(source_directories),
  paste(source_directories, collapse = ", ")
))

skani_tsv_path <- cli_options$`skani-tsv`
dir.create(dirname(skani_tsv_path), recursive = TRUE, showWarnings = FALSE)
skani_wall_seconds <- NA_real_

if (!isTRUE(cli_options$`skip-skani`)) {
  fasta_list_file <- tempfile(pattern = "skani_genome_list_", fileext = ".txt")
  on.exit(unlink(fasta_list_file), add = TRUE)
  writeLines(fasta_files, fasta_list_file)

  skani_log_file <- file.path(results_directory, "skani_triangle.log")
  skani_start_time <- proc.time()[["elapsed"]]
  skani_exit_code <- system2(
    cli_options$`skani-bin`,
    args = c(
      "triangle",
      "-l", fasta_list_file,
      "-E",
      "-s", "70.0",
      "--min-af", "0",
      "-t", as.character(cli_options$threads),
      "-o", skani_tsv_path
    ),
    stdout = skani_log_file,
    stderr = skani_log_file
  )
  skani_wall_seconds <- proc.time()[["elapsed"]] - skani_start_time
  if (skani_exit_code != 0L || !file.exists(skani_tsv_path)) {
    stop(sprintf("skani triangle failed with exit code %d (see %s)", skani_exit_code, skani_log_file))
  }
  cat(sprintf(
    "[select_benchmark_panel.R] skani triangle finished across %d genomes in %.2fs -> %s\n",
    genome_count,
    skani_wall_seconds,
    skani_tsv_path
  ))
} else if (!file.exists(skani_tsv_path)) {
  stop(sprintf("--skip-skani set but --skani-tsv does not exist: %s", skani_tsv_path))
}

cat("[select_benchmark_panel.R] Computing assembly QC metrics across all genomes...\n")
inventory_records <- lapply(fasta_files, function(fasta_path) {
  assembly_statistics <- inspect_fasta_assembly(fasta_path)
  data.table(
    fasta_filename = basename(fasta_path),
    relative_path = fasta_path,
    contig_count = assembly_statistics$contig_count,
    assembly_size_bp = assembly_statistics$assembly_size_bp,
    contig_n50 = assembly_statistics$contig_n50,
    longest_contig_bp = assembly_statistics$longest_contig_bp,
    first_contig_header = assembly_statistics$first_contig_header
  )
})
inventory_table <- rbindlist(inventory_records, use.names = TRUE)
relative_path_lookup <- setNames(inventory_table$relative_path, inventory_table$fasta_filename)
inventory_output_path <- file.path(results_directory, "assembly_inventory.tsv")
fwrite(inventory_table, inventory_output_path, sep = "\t", quote = FALSE)

raw_skani_table <- fread(skani_tsv_path, sep = "\t")
if (nrow(raw_skani_table) > 0L) {
  raw_skani_table[, `:=`(
    ref_file = basename(as.character(Ref_file)),
    query_file = basename(as.character(Query_file)),
    ani_percent = as.numeric(ANI),
    af_ref = as.numeric(Align_fraction_ref),
    af_query = as.numeric(Align_fraction_query)
  )]
  non_self_skani <- raw_skani_table[ref_file != query_file]
  non_self_skani[, `:=`(
    fasta_a = pmin(ref_file, query_file),
    fasta_b = pmax(ref_file, query_file),
    skani_ani = ani_percent,
    skani_af_min = pmin(af_ref, af_query),
    skani_af_max = pmax(af_ref, af_query)
  )]
  non_self_skani <- unique(non_self_skani[, .(fasta_a, fasta_b, skani_ani, skani_af_min, skani_af_max)],
                           by = c("fasta_a", "fasta_b"))
} else {
  non_self_skani <- data.table(
    fasta_a = character(0),
    fasta_b = character(0),
    skani_ani = numeric(0),
    skani_af_min = numeric(0),
    skani_af_max = numeric(0)
  )
}

total_unordered_pairs <- as.numeric(genome_count) * as.numeric(genome_count - 1L) / 2.0
distribution_summary <- list(
  total_genomes = genome_count,
  total_unordered_pairs = total_unordered_pairs,
  skani_wall_seconds = skani_wall_seconds,
  skani_hit_pairs_s70 = nrow(non_self_skani),
  no_skani_hit_pairs_s70 = total_unordered_pairs - nrow(non_self_skani),
  stratum_available_counts = list(
    s1_ani_ge_97_5_af_ge_50 = nrow(non_self_skani[skani_ani >= 97.5 & skani_af_min >= 50.0]),
    s2_ani_93_to_97_5_af_ge_40 = nrow(non_self_skani[skani_ani >= 93.0 & skani_ani < 97.5 & skani_af_min >= 40.0]),
    s3_ani_82_to_93_af_ge_20 = nrow(non_self_skani[skani_ani >= 82.0 & skani_ani < 93.0 & skani_af_min >= 20.0]),
    high_ani_low_af_artifacts = nrow(non_self_skani[skani_ani >= 95.0 & skani_af_min < 10.0])
  ),
  ani_quantiles_among_hits = if (nrow(non_self_skani) > 0L) {
    as.list(round(quantile(non_self_skani$skani_ani, probs = c(0, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 1.0)), 3))
  } else list()
)
write_json(
  distribution_summary,
  file.path(results_directory, "skani_distribution_summary.json"),
  auto_unbox = TRUE,
  pretty = TRUE
)

# Degree within Strata 1-3 helps prioritize connected congeneric clusters when introducing new genomes
extract_taxon_clade <- function(header_strings) {
  cleaned_headers <- sub("^[^ ]+ ", "", as.character(header_strings))
  cleaned_headers <- sub("^MAG: ", "", cleaned_headers)
  cleaned_headers <- sub("^Candidatus ", "Candidatus_", cleaned_headers)
  sub(" .*", "", cleaned_headers)
}

clade_lookup <- setNames(
  extract_taxon_clade(inventory_table$first_contig_header),
  inventory_table$fasta_filename
)
assembly_size_lookup <- setNames(
  as.numeric(inventory_table$assembly_size_bp),
  inventory_table$fasta_filename
)

core_degree_source <- non_self_skani[
  (skani_ani >= 97.5 & skani_af_min >= 50.0) |
    (skani_ani >= 93.0 & skani_ani < 97.5 & skani_af_min >= 40.0) |
    (skani_ani >= 82.0 & skani_ani < 93.0 & skani_af_min >= 20.0)
]
degree_counts_table <- rbindlist(list(
  core_degree_source[, .(fasta_filename = fasta_a)],
  core_degree_source[, .(fasta_filename = fasta_b)]
))[, .(core_degree = .N), by = fasta_filename]

degree_lookup <- setNames(degree_counts_table$core_degree, degree_counts_table$fasta_filename)
get_core_degree <- function(fasta_names) {
  values <- degree_lookup[fasta_names]
  values[is.na(values)] <- 0L
  as.integer(values)
}

selected_rows_list <- list()
selected_pair_keys <- character(0)
selected_genomes <- character(0)
genome_use_counts <- list()
clade_use_counts <- list()

register_selected_pair <- function(pair_record, stratum_label) {
  pair_key <- paste0(pair_record$fasta_a, "||", pair_record$fasta_b)
  if (pair_key %in% selected_pair_keys) {
    return(FALSE)
  }
  selected_pair_keys <<- c(selected_pair_keys, pair_key)
  selected_genomes <<- unique(c(selected_genomes, pair_record$fasta_a, pair_record$fasta_b))
  genome_use_counts[[pair_record$fasta_a]] <<- (genome_use_counts[[pair_record$fasta_a]] %||% 0L) + 1L
  genome_use_counts[[pair_record$fasta_b]] <<- (genome_use_counts[[pair_record$fasta_b]] %||% 0L) + 1L
  pair_clade_name <- unname(clade_lookup[pair_record$fasta_a])
  if (!is.na(pair_clade_name) && nzchar(pair_clade_name)) {
    clade_use_counts[[pair_clade_name]] <<- (clade_use_counts[[pair_clade_name]] %||% 0L) + 1L
  }
  selected_rows_list[[length(selected_rows_list) + 1L]] <<- data.table(
    fasta_a = unname(relative_path_lookup[pair_record$fasta_a]),
    fasta_b = unname(relative_path_lookup[pair_record$fasta_b]),
    stratum = stratum_label,
    skani_ani = round(as.numeric(pair_record$skani_ani), 4),
    skani_af_min = round(as.numeric(pair_record$skani_af_min), 4)
  )
  TRUE
}

`%||%` <- function(left_value, right_value) {
  if (is.null(left_value)) right_value else left_value
}

select_pairs_from_candidates <- function(
  candidate_table,
  stratum_label,
  target_count,
  max_appearances_per_genome = 5L,
  target_mid_ani = NULL,
  max_pairs_per_clade = 6L
) {
  if (nrow(candidate_table) == 0L || target_count <= 0L) {
    return(0L)
  }
  added_count <- 0L
  while (added_count < target_count) {
    pair_keys <- paste0(candidate_table$fasta_a, "||", candidate_table$fasta_b)
    remaining_candidates <- candidate_table[!pair_keys %in% selected_pair_keys]
    if (nrow(remaining_candidates) == 0L) break

    count_a <- vapply(remaining_candidates$fasta_a, function(genome_id) genome_use_counts[[genome_id]] %||% 0L, integer(1))
    count_b <- vapply(remaining_candidates$fasta_b, function(genome_id) genome_use_counts[[genome_id]] %||% 0L, integer(1))
    pair_clade_names <- unname(clade_lookup[remaining_candidates$fasta_a])
    pair_clade_count <- vapply(pair_clade_names, function(clade_name) {
      if (is.na(clade_name) || !nzchar(clade_name)) return(0L)
      clade_use_counts[[clade_name]] %||% 0L
    }, integer(1))
    pair_max_size_bp <- pmax(
      unname(assembly_size_lookup[remaining_candidates$fasta_a]),
      unname(assembly_size_lookup[remaining_candidates$fasta_b])
    )
    effective_clade_cap <- ifelse(
      is.finite(pair_max_size_bp) & pair_max_size_bp > 8000000,
      3L,
      as.integer(max_pairs_per_clade)
    )

    within_both_caps <- remaining_candidates[
      count_a < max_appearances_per_genome &
        count_b < max_appearances_per_genome &
        pair_clade_count < effective_clade_cap
    ]
    within_clade_cap <- remaining_candidates[pair_clade_count < effective_clade_cap]
    pool_table <- if (nrow(within_both_caps) > 0L) {
      within_both_caps
    } else if (nrow(within_clade_cap) > 0L) {
      within_clade_cap
    } else {
      remaining_candidates
    }

    new_genome_cost <- as.integer(!(pool_table$fasta_a %in% selected_genomes)) +
      as.integer(!(pool_table$fasta_b %in% selected_genomes))
    endpoint_degree <- get_core_degree(pool_table$fasta_a) + get_core_degree(pool_table$fasta_b)
    ani_distance_to_mid <- if (!is.null(target_mid_ani)) {
      abs(pool_table$skani_ani - target_mid_ani)
    } else {
      rep(0.0, nrow(pool_table))
    }

    scoring_order <- order(
      new_genome_cost,
      ani_distance_to_mid,
      -endpoint_degree,
      -pool_table$skani_af_min,
      pool_table$fasta_a,
      pool_table$fasta_b
    )
    chosen_row <- pool_table[scoring_order[1L]]
    if (register_selected_pair(chosen_row, stratum_label)) {
      added_count <- added_count + 1L
    } else {
      break
    }
  }
  added_count
}

# Pre-seed Priority Stratum 2 (species boundary: 93.0-97.5% ANI, min_af >= 40%) across 4 ANI sub-bins
stratum2_pool <- non_self_skani[skani_ani >= 93.0 & skani_ani < 97.5 & skani_af_min >= 40.0]
stratum2_subbins <- list(
  list(lower_ani = 93.0, upper_ani = 94.2, quota = 5L, midpoint_ani = 93.6),
  list(lower_ani = 94.2, upper_ani = 95.3, quota = 5L, midpoint_ani = 94.75),
  list(lower_ani = 95.3, upper_ani = 96.4, quota = 5L, midpoint_ani = 95.85),
  list(lower_ani = 96.4, upper_ani = 97.5, quota = 5L, midpoint_ani = 96.95)
)
stratum2_selected <- 0L
for (subbin in stratum2_subbins) {
  subset_pool <- stratum2_pool[skani_ani >= subbin$lower_ani & skani_ani < subbin$upper_ani]
  stratum2_selected <- stratum2_selected + select_pairs_from_candidates(
    subset_pool,
    "S2_species_boundary",
    subbin$quota,
    max_appearances_per_genome = 5L,
    target_mid_ani = subbin$midpoint_ani,
    max_pairs_per_clade = 10L
  )
}
if (stratum2_selected < 20L) {
  stratum2_selected <- stratum2_selected + select_pairs_from_candidates(
    stratum2_pool,
    "S2_species_boundary",
    20L - stratum2_selected,
    max_appearances_per_genome = 8L,
    target_mid_ani = 95.25,
    max_pairs_per_clade = 10L
  )
}

stratum2_deficit <- max(0L, 20L - stratum2_selected)
stratum1_target <- 8L + as.integer(floor(stratum2_deficit * 0.45))
stratum3_target <- 14L + as.integer(ceiling(stratum2_deficit * 0.45))
stratum4_target <- 6L + max(0L, stratum2_deficit - as.integer(floor(stratum2_deficit * 0.45)) - as.integer(ceiling(stratum2_deficit * 0.45)))
if (stratum1_target + stratum2_selected + stratum3_target + stratum4_target < 48L) {
  stratum4_target <- stratum4_target + (48L - (stratum1_target + stratum2_selected + stratum3_target + stratum4_target))
}

# Stratum 1 (same subspecies / high identity: skani_ani >= 97.5%, min_af >= 50%)
stratum1_pool <- non_self_skani[skani_ani >= 97.5 & skani_af_min >= 50.0]
stratum1_selected <- 0L
stratum1_selected <- stratum1_selected + select_pairs_from_candidates(
  stratum1_pool[skani_ani >= 97.5 & skani_ani < 99.0],
  "S1_subspecies_high_ani",
  4L,
  max_appearances_per_genome = 4L,
  target_mid_ani = 98.2,
  max_pairs_per_clade = 3L
)
stratum1_selected <- stratum1_selected + select_pairs_from_candidates(
  stratum1_pool[skani_ani >= 99.0],
  "S1_subspecies_high_ani",
  4L,
  max_appearances_per_genome = 4L,
  target_mid_ani = 99.4,
  max_pairs_per_clade = 3L
)
if (stratum1_selected < stratum1_target) {
  stratum1_selected <- stratum1_selected + select_pairs_from_candidates(
    stratum1_pool,
    "S1_subspecies_high_ani",
    stratum1_target - stratum1_selected,
    max_appearances_per_genome = 6L,
    target_mid_ani = 98.5,
    max_pairs_per_clade = 3L
  )
}

# Stratum 3 (intra-genus distinct species: 82.0% <= skani_ani < 93.0%, min_af >= 20%)
stratum3_pool <- non_self_skani[skani_ani >= 82.0 & skani_ani < 93.0 & skani_af_min >= 20.0]
stratum3_subbins <- list(
  list(lower_ani = 82.0, upper_ani = 86.0, quota = 5L, midpoint_ani = 84.0),
  list(lower_ani = 86.0, upper_ani = 89.5, quota = 5L, midpoint_ani = 87.75),
  list(lower_ani = 89.5, upper_ani = 93.0, quota = 5L, midpoint_ani = 91.25)
)
stratum3_selected <- 0L
for (subbin in stratum3_subbins) {
  subset_pool <- stratum3_pool[skani_ani >= subbin$lower_ani & skani_ani < subbin$upper_ani]
  stratum3_selected <- stratum3_selected + select_pairs_from_candidates(
    subset_pool,
    "S3_intragenus_distinct",
    subbin$quota,
    max_appearances_per_genome = 5L,
    target_mid_ani = subbin$midpoint_ani,
    max_pairs_per_clade = 6L
  )
}
if (stratum3_selected < stratum3_target) {
  stratum3_selected <- stratum3_selected + select_pairs_from_candidates(
    stratum3_pool,
    "S3_intragenus_distinct",
    stratum3_target - stratum3_selected,
    max_appearances_per_genome = 6L,
    target_mid_ani = 88.0,
    max_pairs_per_clade = 6L
  )
}

# Stratum 4 (stress cases: high-ANI/low-AF artifact, fragmented-vs-contiguous draft, ultra-distant)
stratum4_selected <- 0L
required_artifact_a <- "GCA_003243975.1_ASM324397v1_genomic.fa"
required_artifact_b <- "GCA_003244105.1_ASM324410v1_genomic.fa"
low_af_artifacts <- non_self_skani[skani_ani >= 95.0 & skani_af_min < 10.0]
explicit_artifact <- low_af_artifacts[
  (fasta_a == required_artifact_a & fasta_b == required_artifact_b) |
    (fasta_a == required_artifact_b & fasta_b == required_artifact_a)
]
if (nrow(explicit_artifact) >= 1L) {
  if (register_selected_pair(explicit_artifact[1L], "S4_stress_artifact_distant")) {
    stratum4_selected <- stratum4_selected + 1L
  }
} else if (required_artifact_a %in% inventory_table$fasta_filename &&
           required_artifact_b %in% inventory_table$fasta_filename) {
  manual_row <- data.table(
    fasta_a = min(required_artifact_a, required_artifact_b),
    fasta_b = max(required_artifact_a, required_artifact_b),
    skani_ani = NA_real_,
    skani_af_min = NA_real_
  )
  if (register_selected_pair(manual_row, "S4_stress_artifact_distant")) {
    stratum4_selected <- stratum4_selected + 1L
  }
}
if (nrow(low_af_artifacts) > 0L && stratum4_selected < 2L) {
  stratum4_selected <- stratum4_selected + select_pairs_from_candidates(
    low_af_artifacts,
    "S4_stress_artifact_distant",
    1L,
    max_appearances_per_genome = 10L,
    max_pairs_per_clade = 10L
  )
}

# Include low-AF (15-40% AF) incomplete draft boundary pair in 93.0-97.5% ANI if present
incomplete_boundary_pairs <- non_self_skani[skani_ani >= 93.0 & skani_ani < 97.5 & skani_af_min >= 15.0 & skani_af_min < 40.0]
if (nrow(incomplete_boundary_pairs) > 0L && stratum4_selected < stratum4_target) {
  stratum4_selected <- stratum4_selected + select_pairs_from_candidates(
    incomplete_boundary_pairs,
    "S4_stress_artifact_distant",
    min(1L, stratum4_target - stratum4_selected),
    max_appearances_per_genome = 10L,
    max_pairs_per_clade = 10L
  )
}

# Fragmented-vs-contiguous draft pairs (contrast contig_count or contig_n50 across related hit pairs)
inventory_contigs <- setNames(inventory_table$contig_count, inventory_table$fasta_filename)
inventory_n50 <- setNames(inventory_table$contig_n50, inventory_table$fasta_filename)
fragmentation_candidates <- copy(non_self_skani[skani_ani >= 80.0 & skani_af_min >= 20.0])
if (nrow(fragmentation_candidates) > 0L) {
  fragmentation_candidates[, `:=`(
    contigs_a = inventory_contigs[fasta_a],
    contigs_b = inventory_contigs[fasta_b],
    n50_a = inventory_n50[fasta_a],
    n50_b = inventory_n50[fasta_b]
  )]
  fragmentation_candidates[, contig_ratio := pmax(contigs_a, contigs_b) / pmax(1L, pmin(contigs_a, contigs_b))]
  fragmentation_candidates[, n50_ratio := pmax(n50_a, n50_b) / pmax(1.0, pmin(n50_a, n50_b))]
  fragmented_pairs <- fragmentation_candidates[contig_ratio >= 4.0 & n50_ratio >= 4.0]
  if (nrow(fragmented_pairs) > 0L) {
    setorder(fragmented_pairs, -contig_ratio, -n50_ratio)
    stratum4_selected <- stratum4_selected + select_pairs_from_candidates(
      fragmented_pairs[seq_len(min(30L, nrow(fragmented_pairs)))],
      "S4_stress_artifact_distant",
      min(2L, max(0L, stratum4_target - stratum4_selected)),
      max_appearances_per_genome = 10L,
      max_pairs_per_clade = 10L
    )
  }
}

# Ultra-distant stress pairs (reusing already selected panel genomes with zero skani hit at -s 70)
panel_candidates <- sort(unique(selected_genomes))
if (length(panel_candidates) >= 2L && stratum4_selected < stratum4_target) {
  needed_ultra_distant <- stratum4_target - stratum4_selected
  all_panel_pairs <- CJ(fasta_a = panel_candidates, fasta_b = panel_candidates)[fasta_a < fasta_b]
  existing_hit_keys <- paste0(non_self_skani$fasta_a, "||", non_self_skani$fasta_b)
  all_panel_pairs[, .pair_key := paste0(fasta_a, "||", fasta_b)]
  distant_pool <- all_panel_pairs[!.pair_key %in% selected_pair_keys & !.pair_key %in% existing_hit_keys]
  if (nrow(distant_pool) > 0L) {
    distant_pool[, `:=`(
      taxonomy_a = sub("^([^ ]+ [^ ]+).*", "\\1", setNames(inventory_table$first_contig_header, inventory_table$fasta_filename)[fasta_a]),
      taxonomy_b = sub("^([^ ]+ [^ ]+).*", "\\1", setNames(inventory_table$first_contig_header, inventory_table$fasta_filename)[fasta_b])
    )]
    setorder(distant_pool, fasta_a, fasta_b)
    added_distant <- 0L
    for (row_index in seq_len(nrow(distant_pool))) {
      if (added_distant >= needed_ultra_distant) break
      candidate_distant <- data.table(
        fasta_a = distant_pool$fasta_a[row_index],
        fasta_b = distant_pool$fasta_b[row_index],
        skani_ani = NA_real_,
        skani_af_min = NA_real_
      )
      if (register_selected_pair(candidate_distant, "S4_stress_artifact_distant")) {
        added_distant <- added_distant + 1L
        stratum4_selected <- stratum4_selected + 1L
      }
    }
  }
}

manifest_table <- rbindlist(selected_rows_list, use.names = TRUE)
fwrite(manifest_table, manifest_output_path, sep = "\t", na = "NA", quote = FALSE)

unique_panel_files <- sort(unique(c(basename(manifest_table$fasta_a), basename(manifest_table$fasta_b))))
panel_appearances <- table(c(basename(manifest_table$fasta_a), basename(manifest_table$fasta_b)))
unique_genome_table <- inventory_table[fasta_filename %in% unique_panel_files]
unique_genome_table[, panel_pair_count := as.integer(panel_appearances[fasta_filename])]
setorder(unique_genome_table, fasta_filename)
fwrite(unique_genome_table, unique_genomes_path, sep = "\t", quote = FALSE)

cat(sprintf(
  "[select_benchmark_panel.R] Selected %d total pairs across %d unique FASTAs:\n  S1=%d | S2=%d | S3=%d | S4=%d\n",
  nrow(manifest_table),
  nrow(unique_genome_table),
  stratum1_selected,
  stratum2_selected,
  stratum3_selected,
  stratum4_selected
))
cat(sprintf(
  "[select_benchmark_panel.R] Wrote:\n  manifest: %s\n  unique:   %s\n",
  manifest_output_path,
  unique_genomes_path
))
