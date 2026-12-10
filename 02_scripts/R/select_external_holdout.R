#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(jsonlite)
})

option_spec_list <- list(
  make_option(c("--skani-tsv"), type = "character", default = "04_results/cohorts/skani_all_895_genomes.tsv",
              help = "All-vs-all skani pairwise table across bacterial genomes"),
  make_option(c("--inventory-tsv"), type = "character", default = "04_results/cohorts/cohort_inventory.tsv",
              help = "Cohort genome inventory with QC length and GC percentage"),
  make_option(c("--train-manifest"), type = "character", default = "01_data/ggdc_benchmark/milestone2_n56_manifest.tsv",
              help = "Existing calibration training manifest whose pairs must be strictly excluded"),
  make_option(c("--out-manifest"), type = "character", default = "01_data/ggdc_benchmark/holdout_external_manifest.tsv",
              help = "Output external holdout manifest TSV path"),
  make_option(c("--out-summary"), type = "character", default = "04_results/ggdc_holdout_bundles/holdout_selection_summary.json",
              help = "Output JSON summary path"),
  make_option(c("--max-hubs"), type = "integer", default = 5L,
              help = "Maximum number of star hubs [default: %default]"),
  make_option(c("--max-refs-per-hub"), type = "integer", default = 9L,
              help = "Maximum reference genomes per star hub [default: %default]"),
  make_option(c("--target-pairs"), type = "integer", default = 35L,
              help = "Target total unseen pairs across star hubs [default: %default]")
)

parsed_args <- parse_args(OptionParser(option_list = option_spec_list))

normalize_isolate_key <- function(fasta_filename) {
  clean_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", fasta_filename)
  if (grepl("^GC[FA]_", clean_stem)) {
    return(sub("^(GC[FA]_[0-9]+\\.[0-9]+).*$", "\\1", clean_stem))
  }
  prefix_token <- sub("_.*$", "", clean_stem)
  sub("^((?:P|UV)[0-9]+)[a-z]$", "\\1", prefix_token)
}

build_canonical_pair_key <- function(name_alpha, name_beta) {
  ifelse(name_alpha < name_beta, paste0(name_alpha, "__", name_beta), paste0(name_beta, "__", name_alpha))
}

infer_direct_genus_from_path <- function(file_path_vec) {
  vapply(file_path_vec, function(single_path) {
    header_line <- tryCatch(readLines(single_path, n = 1L, warn = FALSE)[1L], error = function(err_obj) "")
    base_name <- basename(single_path)
    known_genera <- c(
      "Streptomyces", "Microbacterium", "Pseudarthrobacter", "Arthrobacter",
      "Clostridium", "Pseudomonas", "Rhodococcus", "Bacillus",
      "Flavobacterium", "Mycobacterium", "Paenarthrobacter", "Glutamicibacter",
      "Nocardioides", "Janthinobacterium", "Pedobacter", "Sphingomonas"
    )
    for (genus_candidate in known_genera) {
      if (grepl(genus_candidate, header_line, ignore.case = TRUE) ||
          grepl(genus_candidate, base_name, ignore.case = TRUE)) {
        return(genus_candidate)
      }
    }
    if (grepl("\\.fasta$", base_name)) {
      return("Streptomyces")
    }
    header_match <- regmatches(header_line, regexpr("MAG:\\s+[A-Z][a-z]{3,}|\\.[0-9]+\\s+[A-Z][a-z]{3,}", header_line))
    if (length(header_match) == 1L && nzchar(header_match)) {
      cleaned_genus <- sub("^.*\\s+", "", header_match)
      if (!(cleaned_genus %in% c("Candidatus", "Uncultured", "Unknown", "Bacterium"))) {
        return(cleaned_genus)
      }
    }
    return("Other")
  }, character(1))
}

classify_stratum_label <- function(ani_value, af_min_value) {
  ifelse(
    ani_value >= 98.0 & af_min_value >= 60.0,
    "S1_upper_consortia",
    ifelse(
      ani_value >= 93.5 & ani_value < 98.0 & af_min_value >= 35.0,
      "S2_species_boundary",
      "S3_intragenus_distinct"
    )
  )
}

if (!file.exists(parsed_args$`skani-tsv`)) stop("Missing --skani-tsv")
if (!file.exists(parsed_args$`inventory-tsv`)) stop("Missing --inventory-tsv")
if (!file.exists(parsed_args$`train-manifest`)) stop("Missing --train-manifest")

raw_inventory <- fread(parsed_args$`inventory-tsv`)
raw_inventory[, file_path := sub("^\\./", "", file_path)]
raw_inventory[, filename := basename(file_path)]
raw_inventory[, isolate_key := vapply(filename, normalize_isolate_key, character(1))]
raw_inventory[, ext_rank := ifelse(grepl("\\.fasta$", filename), 1L, ifelse(grepl("\\.fna$", filename), 2L, 3L))]
setorder(raw_inventory, isolate_key, ext_rank, -total_bp, filename)
dedup_inventory <- raw_inventory[!duplicated(isolate_key)]

train_manifest_table <- fread(parsed_args$`train-manifest`)
train_column_first <- if ("fasta_a" %in% names(train_manifest_table)) "fasta_a" else "query_fasta"
train_column_second <- if ("fasta_b" %in% names(train_manifest_table)) "fasta_b" else "ref_fasta"

train_base_first <- basename(train_manifest_table[[train_column_first]])
train_base_second <- basename(train_manifest_table[[train_column_second]])
train_key_first <- vapply(train_base_first, normalize_isolate_key, character(1))
train_key_second <- vapply(train_base_second, normalize_isolate_key, character(1))

excluded_pair_keys <- unique(c(
  build_canonical_pair_key(train_base_first, train_base_second),
  build_canonical_pair_key(train_key_first, train_key_second)
))

# Track all genomes already used in n=56 to bias unseen-genus / unseen-genome diversity cleanly
train_used_isolate_keys <- unique(c(train_key_first, train_key_second))

skani_raw <- fread(parsed_args$`skani-tsv`)
skani_raw[, ref_base := basename(Ref_file)]
skani_raw[, qry_base := basename(Query_file)]
skani_raw[, min_af := pmin(Align_fraction_ref, Align_fraction_query)]
skani_raw[, ref_isolate := vapply(ref_base, normalize_isolate_key, character(1))]
skani_raw[, qry_isolate := vapply(qry_base, normalize_isolate_key, character(1))]
skani_raw[, raw_pair_key := build_canonical_pair_key(ref_base, qry_base)]
skani_raw[, isolate_pair_key := build_canonical_pair_key(ref_isolate, qry_isolate)]

# Keep deduplicated canonical representatives only and drop self or training pairs
representative_lookup <- dedup_inventory[, .(filename, file_path, isolate_key, total_bp, contig_n50, gc_pct)]
edges_filtered <- skani_raw[
  ref_base %in% representative_lookup$filename &
    qry_base %in% representative_lookup$filename &
    ref_isolate != qry_isolate &
    !(raw_pair_key %in% excluded_pair_keys) &
    !(isolate_pair_key %in% excluded_pair_keys) &
    ANI >= 81.5 &
    min_af >= 5.0
]
edges_filtered <- edges_filtered[!duplicated(isolate_pair_key)]

edges_annotated <- merge(
  edges_filtered,
  representative_lookup[, .(ref_base = filename, ref_path = file_path, ref_gc = gc_pct, ref_bp = total_bp)],
  by = "ref_base",
  all.x = TRUE
)
edges_annotated <- merge(
  edges_annotated,
  representative_lookup[, .(qry_base = filename, qry_path = file_path, qry_gc = gc_pct, qry_bp = total_bp)],
  by = "qry_base",
  all.x = TRUE
)
edges_annotated[, delta_gc_abs := abs(ref_gc - qry_gc)]
edges_annotated <- edges_annotated[delta_gc_abs <= 1.0 & ref_bp >= 1500000 & qry_bp >= 1500000]
edges_annotated[, stratum := classify_stratum_label(ANI, min_af)]
edges_annotated[, is_species_cliff := (ANI >= 95.2 & ANI <= 98.0 & min_af >= 35.0)]
edges_annotated[, is_core_gap_zone := (ANI >= 96.0 & ANI <= 97.2 & min_af >= 35.0)]
edges_annotated[, both_unseen_in_train := (!(ref_isolate %in% train_used_isolate_keys) & !(qry_isolate %in% train_used_isolate_keys))]

# Infer genus from each FASTA header and propagate from ANI>=84% cluster neighbors when assembly headers are bare contig IDs
candidate_files_table <- unique(rbindlist(list(
  edges_annotated[, .(filename = ref_base, file_path = ref_path)],
  edges_annotated[, .(filename = qry_base, file_path = qry_path)]
)))
candidate_files_table[, direct_genus := infer_direct_genus_from_path(file_path)]
genus_lookup_vector <- setNames(candidate_files_table$direct_genus, candidate_files_table$filename)

directed_temp_left <- edges_annotated[ANI >= 84.0, .(hub_file = ref_base, partner_file = qry_base, ANI = ANI)]
directed_temp_right <- edges_annotated[ANI >= 84.0, .(hub_file = qry_base, partner_file = ref_base, ANI = ANI)]
genus_propagation_table <- rbindlist(list(directed_temp_left, directed_temp_right))
genus_propagation_table[, partner_genus := unname(genus_lookup_vector[partner_file])]
genus_propagation_table <- genus_propagation_table[partner_genus != "Other"]
setorder(genus_propagation_table, hub_file, -ANI)
inferred_neighbor_genus <- genus_propagation_table[!duplicated(hub_file), .(filename = hub_file, neighbor_genus = partner_genus)]

candidate_files_table <- merge(candidate_files_table, inferred_neighbor_genus, by = "filename", all.x = TRUE)
candidate_files_table[, resolved_genus := ifelse(direct_genus != "Other", direct_genus, ifelse(!is.na(neighbor_genus), neighbor_genus, "Other"))]
resolved_genus_map <- setNames(candidate_files_table$resolved_genus, candidate_files_table$filename)

# Build directed incidence table so every candidate hub lists all eligible neighbors
directed_from_reference <- edges_annotated[, .(
  hub_file = ref_base,
  hub_path = ref_path,
  hub_isolate = ref_isolate,
  hub_gc = ref_gc,
  ref_file = qry_base,
  ref_path = qry_path,
  ref_isolate = qry_isolate,
  ref_gc = qry_gc,
  skani_ani = ANI,
  skani_af_min = min_af,
  delta_gc_abs = delta_gc_abs,
  stratum = stratum,
  is_species_cliff = is_species_cliff,
  is_core_gap_zone = is_core_gap_zone,
  both_unseen_in_train = both_unseen_in_train,
  isolate_pair_key = isolate_pair_key
)]
directed_from_query <- edges_annotated[, .(
  hub_file = qry_base,
  hub_path = qry_path,
  hub_isolate = qry_isolate,
  hub_gc = qry_gc,
  ref_file = ref_base,
  ref_path = ref_path,
  ref_isolate = ref_isolate,
  ref_gc = ref_gc,
  skani_ani = ANI,
  skani_af_min = min_af,
  delta_gc_abs = delta_gc_abs,
  stratum = stratum,
  is_species_cliff = is_species_cliff,
  is_core_gap_zone = is_core_gap_zone,
  both_unseen_in_train = both_unseen_in_train,
  isolate_pair_key = isolate_pair_key
)]
directed_edges <- rbindlist(list(directed_from_reference, directed_from_query))

# Score every edge so Priority 1 (core 65-75% gap + species cliff) and Priority 2 float to top
directed_edges[, edge_priority := ifelse(
  is_core_gap_zone,
  140.0 - abs(skani_ani - 96.6) * 8.0 + ifelse(both_unseen_in_train, 5.0, 0.0),
  ifelse(
    is_species_cliff,
    100.0 - abs(skani_ani - 96.0) * 4.0 + ifelse(both_unseen_in_train, 5.0, 0.0),
    ifelse(
      stratum == "S2_species_boundary",
      75.0 - abs(skani_ani - 95.8) * 3.0,
      ifelse(stratum == "S3_intragenus_distinct", 45.0 + skani_af_min * 0.2, 35.0 + skani_af_min * 0.1)
    )
  )
)]

# Curate greedy vertex-disjoint hubs respecting required anchor constraints cleanly:
# 1) Required species-cliff hub containing P12468.fasta <-> P5369.fasta (selecting hub with richest neighborhood)
# 2) Required Microbacterium anchor microbacterium_fma12.contigs.fna
# 3) Highest-scoring unseen low-GC (<45%) hub if available
# 4) Remaining hubs maximizing species-cliff density and taxonomic/stratum diversity
select_references_for_hub <- function(hub_candidates_dt, used_isolates_vec, max_refs_limit) {
  available_table <- hub_candidates_dt[!(ref_isolate %in% used_isolates_vec)]
  if (nrow(available_table) == 0L) {
    return(available_table)
  }
  setorder(available_table, -is_core_gap_zone, -is_species_cliff, -edge_priority, -skani_af_min, ref_file)
  # Keep all 60-80% dDDH cliff pairs first, then S2, S1 (>80% controls), and S3 intragenus anchors
  cliff_rows <- available_table[is_species_cliff == TRUE]
  other_stratum_two <- available_table[is_species_cliff == FALSE & stratum == "S2_species_boundary"]
  stratum_three_rows <- available_table[stratum == "S3_intragenus_distinct"]
  stratum_one_rows <- available_table[stratum == "S1_upper_consortia"]

  ordered_picks <- rbindlist(list(
    cliff_rows,
    other_stratum_two,
    head(stratum_one_rows, 2L),
    head(stratum_three_rows, 4L),
    available_table
  ))
  ordered_picks <- ordered_picks[!duplicated(ref_isolate)]
  head(ordered_picks, max_refs_limit)
}

used_isolates <- character(0)
selected_hub_tables <- list()
hub_counter <- 0L

add_selected_hub <- function(candidate_hub_file, max_refs_cap) {
  if (candidate_hub_file %in% names(selected_hub_tables)) {
    return(FALSE)
  }
  hub_subset <- directed_edges[hub_file == candidate_hub_file]
  if (nrow(hub_subset) == 0L) {
    return(FALSE)
  }
  hub_isolate_key <- hub_subset$hub_isolate[1L]
  if (hub_isolate_key %in% used_isolates) {
    return(FALSE)
  }
  picked_rows <- select_references_for_hub(hub_subset, c(used_isolates, hub_isolate_key), max_refs_cap)
  if (nrow(picked_rows) == 0L) {
    return(FALSE)
  }
  hub_counter <<- hub_counter + 1L
  picked_rows[, hub_id := sprintf("holdout_hub_%02d", hub_counter)]
  selected_hub_tables[[candidate_hub_file]] <<- picked_rows
  used_isolates <<- unique(c(used_isolates, hub_isolate_key, picked_rows$ref_isolate))
  return(TRUE)
}

# Anchor 1: Hub paired with P12468.fasta <-> P5369.fasta (choose whichever hub yields richer unseen cliff panel)
anchor_pair_edge <- edges_annotated[
  (ref_base == "P5369.fasta" & qry_base == "P12468.fasta") |
    (ref_base == "P12468.fasta" & qry_base == "P5369.fasta")
]
if (nrow(anchor_pair_edge) != 1L) {
  stop("Mandatory holdout pair P12468.fasta <-> P5369.fasta missing from eligible unseen candidate edges")
}
p5369_count <- nrow(directed_edges[hub_file == "P5369.fasta"])
p12468_count <- nrow(directed_edges[hub_file == "P12468.fasta"])
preferred_strep_hub <- if (p5369_count >= p12468_count) "P5369.fasta" else "P12468.fasta"
add_selected_hub(preferred_strep_hub, min(parsed_args$`max-refs-per-hub`, 9L))

# Anchor 2: microbacterium_fma12.contigs.fna with top unseen Microbacterium neighbors
if ("microbacterium_fma12.contigs.fna" %in% directed_edges$hub_file) {
  add_selected_hub("microbacterium_fma12.contigs.fna", min(parsed_args$`max-refs-per-hub`, 5L))
}

# Anchor 3: Low-GC (<45%) unseen star hub with >= 3 neighbors for GC-extreme validation
low_gc_hub_statistics <- directed_edges[
  hub_gc < 45.0 & !(hub_isolate %in% used_isolates) & !(ref_isolate %in% used_isolates),
  .(
    n_pairs = .N,
    n_cliff = sum(is_species_cliff),
    score = sum(edge_priority)
  ),
  by = hub_file
][n_pairs >= 3L]
if (nrow(low_gc_hub_statistics) > 0L) {
  setorder(low_gc_hub_statistics, -n_cliff, -n_pairs, -score, hub_file)
  add_selected_hub(low_gc_hub_statistics$hub_file[1L], min(parsed_args$`max-refs-per-hub`, 4L))
}

# Remaining slots: greedily pick hubs maximizing unseen species-cliff coverage + distinct genus
while (hub_counter < parsed_args$`max-hubs` &&
       sum(vapply(selected_hub_tables, nrow, integer(1))) < parsed_args$`target-pairs`) {
  remaining_budget <- parsed_args$`target-pairs` - sum(vapply(selected_hub_tables, nrow, integer(1)))
  per_hub_limit <- min(parsed_args$`max-refs-per-hub`, max(4L, remaining_budget))

  candidate_pool <- directed_edges[!(hub_isolate %in% used_isolates) & !(ref_isolate %in% used_isolates)]
  if (nrow(candidate_pool) == 0L) {
    break
  }
  selected_genera <- unique(unname(resolved_genus_map[names(selected_hub_tables)]))
  hub_scores <- candidate_pool[
    ,
    .(
      hub_isolate_val = hub_isolate[1L],
      n_pairs = min(.N, per_hub_limit),
      n_core_gap = sum(is_core_gap_zone),
      n_cliff = sum(is_species_cliff),
      n_unseen = sum(both_unseen_in_train),
      mean_gc = mean(hub_gc),
      total_priority = sum(sort(edge_priority, decreasing = TRUE)[seq_len(min(.N, per_hub_limit))])
    ),
    by = hub_file
  ][n_pairs >= 3L]

  if (nrow(hub_scores) == 0L) {
    break
  }
  hub_scores[, hub_genus := unname(resolved_genus_map[hub_file])]
  hub_scores[, novel_genus_bonus := ifelse(!(hub_genus %in% c(selected_genera, "Other")) & n_cliff >= 1L, 220.0, 0.0)]
  hub_scores[, unseen_hub_bonus := ifelse(!(hub_isolate_val %in% train_used_isolate_keys), 80.0, 0.0)]
  hub_scores[, final_rank_score := novel_genus_bonus + unseen_hub_bonus + n_core_gap * 95.0 + n_cliff * 75.0 + total_priority * 0.15]
  setorder(hub_scores, -final_rank_score, -n_cliff, -n_pairs, hub_file)
  added_flag <- add_selected_hub(hub_scores$hub_file[1L], per_hub_limit)
  if (!added_flag) {
    break
  }
}

final_holdout_table <- rbindlist(selected_hub_tables)
if (nrow(final_holdout_table) == 0L) {
  stop("Holdout selection produced zero pairs")
}

# Assign readable resolved genus hint from assembly headers + neighbor propagation
final_holdout_table[, genus_hint := unname(resolved_genus_map[hub_file])]
final_holdout_table[, fasta_a := hub_path]
final_holdout_table[, fasta_b := ref_path]
final_holdout_table[, gc_a := round(hub_gc, 4)]
final_holdout_table[, gc_b := round(ref_gc, 4)]
final_holdout_table[, skani_ani := round(skani_ani, 2)]
final_holdout_table[, skani_af_min := round(skani_af_min, 2)]
final_holdout_table[, delta_gc_abs := round(delta_gc_abs, 4)]

output_table <- final_holdout_table[, .(
  fasta_a,
  fasta_b,
  hub_id,
  stratum,
  skani_ani,
  skani_af_min,
  gc_a,
  gc_b,
  delta_gc_abs,
  genus_hint
)]

# Hard guardrail assertions: zero training overlap & zero duplicate pairs
holdout_pair_keys <- build_canonical_pair_key(basename(output_table$fasta_a), basename(output_table$fasta_b))
holdout_isolate_keys <- build_canonical_pair_key(
  vapply(basename(output_table$fasta_a), normalize_isolate_key, character(1)),
  vapply(basename(output_table$fasta_b), normalize_isolate_key, character(1))
)
stopifnot(
  length(intersect(holdout_pair_keys, excluded_pair_keys)) == 0L,
  length(intersect(holdout_isolate_keys, excluded_pair_keys)) == 0L,
  uniqueN(holdout_isolate_keys) == nrow(output_table)
)

dir.create(dirname(parsed_args$`out-manifest`), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(parsed_args$`out-summary`), recursive = TRUE, showWarnings = FALSE)
fwrite(output_table, parsed_args$`out-manifest`, sep = "\t")

hub_summary_table <- final_holdout_table[
  ,
  .(
    hub_genome = basename(hub_path[1L]),
    genus_hint = genus_hint[1L],
    hub_gc_pct = round(hub_gc[1L], 2),
    ref_count = .N,
    species_cliff_count = sum(is_species_cliff),
    ani_min = min(skani_ani),
    ani_max = max(skani_ani)
  ),
  by = hub_id
]

summary_payload <- list(
  total_inventory_genomes = nrow(raw_inventory),
  deduplicated_genomes = nrow(dedup_inventory),
  training_excluded_pairs = nrow(train_manifest_table),
  overlap_with_training = 0L,
  holdout_pairs = nrow(output_table),
  unique_genomes = length(unique(c(output_table$fasta_a, output_table$fasta_b))),
  hub_count = nrow(hub_summary_table),
  species_cliff_94_5_to_98_ani_count = sum(final_holdout_table$is_species_cliff),
  stratum_counts = as.list(table(output_table$stratum)),
  genus_counts = as.list(table(output_table$genus_hint)),
  gc_pct_range = c(min(c(output_table$gc_a, output_table$gc_b)), max(c(output_table$gc_a, output_table$gc_b))),
  ani_range = c(min(output_table$skani_ani), max(output_table$skani_ani)),
  hubs = hub_summary_table
)
write_json(summary_payload, parsed_args$`out-summary`, auto_unbox = TRUE, pretty = TRUE)

message(sprintf(
  "[select_external_holdout.R] Selected %d unseen holdout pairs across %d star hubs (%d unique genomes, 0 training overlap)",
  nrow(output_table), nrow(hub_summary_table), summary_payload$unique_genomes
))
message(sprintf(
  "[select_external_holdout.R] Species-cliff (94.5-98%% ANI): %d | GC range: [%.2f%%, %.2f%%] | ANI range: [%.2f%%, %.2f%%]",
  summary_payload$species_cliff_94_5_to_98_ani_count,
  summary_payload$gc_pct_range[1], summary_payload$gc_pct_range[2],
  summary_payload$ani_range[1], summary_payload$ani_range[2]
))
print(hub_summary_table)
