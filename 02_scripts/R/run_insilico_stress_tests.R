#!/usr/bin/env Rscript
# run_insilico_stress_tests.R — Experiment C: Deterministic in-silico draft
# fragmentation, incompleteness, foreign DNA contamination, and 50 kb shared
# mobile-element spike-in stress tests for dddh Formula 1/2/3 and QC guardrails.

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

read_fasta_contigs <- function(fasta_path) {
  raw_lines <- readLines(fasta_path, warn = FALSE)
  is_header <- startsWith(raw_lines, ">")
  contig_ids <- cumsum(is_header)
  seq_mask <- (!is_header) & nzchar(raw_lines)
  contig_groups <- split(raw_lines[seq_mask], contig_ids[seq_mask])
  vapply(contig_groups, function(chunk_vec) toupper(gsub("\\s+", "", paste0(chunk_vec, collapse = ""))), character(1L), USE.NAMES = FALSE)
}

write_fasta_contigs <- function(contig_sequences, output_path, header_prefix = "sim_ctg") {
  file_conn <- file(output_path, open = "wt")
  on.exit(close(file_conn), add = TRUE)
  for (contig_index in seq_along(contig_sequences)) {
    sequence_string <- contig_sequences[contig_index]
    seq_len <- nchar(sequence_string)
    if (seq_len == 0L) next
    writeLines(sprintf(">%s_%05d len=%d", header_prefix, contig_index, seq_len), con = file_conn)
    chunk_starts <- seq.int(1L, seq_len, by = 80L)
    chunk_ends <- pmin(chunk_starts + 79L, seq_len)
    writeLines(substring(sequence_string, chunk_starts, chunk_ends), con = file_conn)
  }
}

shred_genome_to_target_contigs <- function(contig_sequences, target_contig_count, random_seed) {
  set.seed(random_seed)
  concatenated_dna <- paste0(contig_sequences, collapse = "")
  total_bases <- nchar(concatenated_dna)
  if (target_contig_count <= 1L || total_bases < target_contig_count * 500L) {
    return(concatenated_dna)
  }
  # Sample interior breakpoints deterministically with minimum spacing >= 500 bp
  raw_weights <- stats::rexp(target_contig_count, rate = 1.0)
  scaled_lengths <- pmax(500L, as.integer(round(total_bases * raw_weights / sum(raw_weights))))
  length_diff <- total_bases - sum(scaled_lengths)
  scaled_lengths[1L] <- scaled_lengths[1L] + length_diff
  if (scaled_lengths[1L] < 500L) {
    # Fallback to uniform splits
    base_piece <- floor(total_bases / target_contig_count)
    scaled_lengths <- rep(base_piece, target_contig_count)
    scaled_lengths[target_contig_count] <- total_bases - base_piece * (target_contig_count - 1L)
  }
  end_coords <- cumsum(scaled_lengths)
  start_coords <- c(1L, end_coords[-length(end_coords)] + 1L)
  substring(concatenated_dna, start_coords, end_coords)
}

drop_fraction_of_genome <- function(contig_sequences, drop_fraction, random_seed) {
  # Shred into 100 uniform blocks and randomly drop drop_fraction of blocks
  block_count <- 100L
  concatenated_dna <- paste0(contig_sequences, collapse = "")
  total_bases <- nchar(concatenated_dna)
  block_size <- floor(total_bases / block_count)
  start_coords <- seq.int(1L, by = block_size, length.out = block_count)
  end_coords <- c(start_coords[-1L] - 1L, total_bases)
  blocks <- substring(concatenated_dna, start_coords, end_coords)
  set.seed(random_seed)
  drop_count <- as.integer(round(block_count * drop_fraction))
  keep_indices <- sort(sample.int(block_count, size = block_count - drop_count, replace = FALSE))
  blocks[keep_indices]
}

extract_foreign_dna_contigs <- function(foreign_sequences, target_bp, random_seed) {
  set.seed(random_seed)
  joined_foreign <- paste0(foreign_sequences, collapse = "")
  foreign_len <- nchar(joined_foreign)
  actual_bp <- min(as.integer(round(target_bp)), foreign_len - 100L)
  start_pos <- sample.int(max(1L, foreign_len - actual_bp), size = 1L)
  foreign_slice <- substring(joined_foreign, start_pos, start_pos + actual_bp - 1L)
  # Split foreign DNA into 10 contigs mimicking contaminant bin fragments
  shred_genome_to_target_contigs(foreign_slice, target_contig_count = 10L, random_seed = random_seed + 17L)
}

generate_synthetic_mobile_element <- function(element_length = 50000L, random_seed = 20261215L) {
  set.seed(random_seed)
  alphabet_bases <- c("A", "C", "G", "T")
  paste0(sample(alphabet_bases, size = element_length, replace = TRUE), collapse = "")
}

compute_contig_n50_bp <- function(contig_sequences) {
  lengths_desc <- sort(nchar(contig_sequences), decreasing = TRUE)
  half_total <- sum(lengths_desc) / 2.0
  lengths_desc[which(cumsum(lengths_desc) >= half_total)[1L]]
}

main <- function() {
  output_directory <- "04_results/v3_experiments/experiment_c"
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  temp_scratch <- tempfile("dddh_insilico_stress_")
  dir.create(temp_scratch, recursive = TRUE)
  on.exit(unlink(temp_scratch, recursive = TRUE, force = TRUE), add = TRUE)

  # 6 congeneric validated pairs spanning ~41%-87% dDDH + 2 unrelated cross-genus pairs
  congeneric_pairs <- data.table(
    pair_tag = c(
      "Micro_44pct",
      "Clost_41pct",
      "Pseud_67pct",
      "Pseud_73pct",
      "Strep_71pct",
      "Strep_87pct"
    ),
    regime = c(
      "Intragenus distinct (~40-45%)",
      "Intragenus distinct (~40-45%)",
      "Species boundary (67-73%)",
      "Species boundary (67-73%)",
      "Species boundary (67-73%)",
      "Subspecies (>85%)"
    ),
    genus = c("Microbacterium", "Clostridium", "Pseudarthrobacter", "Pseudarthrobacter", "Streptomyces", "Streptomyces"),
    ggdc_f2_ref = c(44.5, 41.1, 67.3, 72.6, 71.4, 87.4),
    query_fasta = c(
      "01_data/bacterial_genomes/microbacterium_fma12.contigs.fna",
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa",
      "01_data/bacterial_genomes/P13533_JMF-2205-11-0037A-ONT.fa",
      "01_data/bacterial_genomes/P13533_JMF-2205-11-0037A-ONT.fa",
      "01_data/bacterial_genomes/P5369.fasta",
      "01_data/bacterial_genomes/P5371_JMF-2205-11-0004A-ONT.fa"
    ),
    ref_fasta = c(
      "01_data/bacterial_genomes/GCF_014192415.1_ASM1419241v1_genomic.fna",
      "01_data/bacterial_genomes/GCF_053580365.1_ASM5358036v1_genomic.fa",
      "01_data/bacterial_genomes/GCF_050156205.1_ASM5015620v1_genomic.fa",
      "01_data/bacterial_genomes/UV294A_JMF-2209-13-0058A-ONT.fa",
      "01_data/bacterial_genomes/P12468.fasta",
      "01_data/bacterial_genomes/GCF_026627445.1_ASM2662744v1_genomic.fa"
    ),
    foreign_donor = c(
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa",
      "01_data/bacterial_genomes/microbacterium_fma12.contigs.fna",
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa",
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa",
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa",
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa"
    )
  )

  unrelated_pairs <- data.table(
    pair_tag = c("Unrelated_Micro_vs_Clost", "Unrelated_Pseudarth_vs_Pseudom"),
    query_fasta = c(
      "01_data/bacterial_genomes/microbacterium_fma12.contigs.fna",
      "01_data/bacterial_genomes/P13533_JMF-2205-11-0037A-ONT.fa"
    ),
    ref_fasta = c(
      "01_data/bacterial_genomes/GCF_050717535.1_ASM5071753v1_genomic.fa",
      "01_data/bacterial_genomes/GCF_039888995.1_ASM3988899v1_genomic.fa"
    )
  )

  # Cache parsed query and foreign contigs
  contig_cache <- list()
  load_cached_contigs <- function(fasta_path) {
    if (is.null(contig_cache[[fasta_path]])) {
      contig_cache[[fasta_path]] <<- read_fasta_contigs(fasta_path)
    }
    contig_cache[[fasta_path]]
  }

  manifest_rows <- list()
  metadata_rows <- list()
  pair_counter <- 0L

  # Build perturbed assemblies for 6 congeneric pairs
  for (row_index in seq_len(nrow(congeneric_pairs))) {
    current_row <- congeneric_pairs[row_index]
    query_contigs <- load_cached_contigs(current_row$query_fasta)
    donor_contigs <- load_cached_contigs(current_row$foreign_donor)
    total_query_bp <- sum(nchar(query_contigs))

    perturbation_specs <- list(
      list(group = "Baseline", level = "Unperturbed", seqs = NULL),
      list(group = "Fragmentation", level = "100 contigs", seqs = shred_genome_to_target_contigs(query_contigs, 100L, 2026100L + row_index)),
      list(group = "Fragmentation", level = "300 contigs", seqs = shred_genome_to_target_contigs(query_contigs, 300L, 2026300L + row_index)),
      list(group = "Fragmentation", level = "600 contigs", seqs = shred_genome_to_target_contigs(query_contigs, 600L, 2026600L + row_index)),
      list(group = "Incompleteness", level = "10% dropped", seqs = drop_fraction_of_genome(query_contigs, 0.10, 2027100L + row_index)),
      list(group = "Incompleteness", level = "25% dropped", seqs = drop_fraction_of_genome(query_contigs, 0.25, 2027250L + row_index)),
      list(group = "Incompleteness", level = "40% dropped", seqs = drop_fraction_of_genome(query_contigs, 0.40, 2027400L + row_index)),
      list(group = "Contamination", level = "5% foreign DNA", seqs = c(query_contigs, extract_foreign_dna_contigs(donor_contigs, 0.05 * total_query_bp, 2028050L + row_index))),
      list(group = "Contamination", level = "15% foreign DNA", seqs = c(query_contigs, extract_foreign_dna_contigs(donor_contigs, 0.15 * total_query_bp, 2028150L + row_index)))
    )

    for (spec_index in seq_along(perturbation_specs)) {
      spec_item <- perturbation_specs[[spec_index]]
      pair_counter <- pair_counter + 1L
      if (is.null(spec_item$seqs)) {
        staged_query <- current_row$query_fasta
        query_n50 <- compute_contig_n50_bp(query_contigs)
        query_n_contigs <- length(query_contigs)
      } else {
        staged_query <- file.path(temp_scratch, sprintf("pert_%03d_%s.fna", pair_counter, current_row$pair_tag))
        write_fasta_contigs(spec_item$seqs, staged_query, header_prefix = sprintf("p%03d", pair_counter))
        query_n50 <- compute_contig_n50_bp(spec_item$seqs)
        query_n_contigs <- length(spec_item$seqs)
      }
      manifest_rows[[pair_counter]] <- data.table(fasta_a = staged_query, fasta_b = current_row$ref_fasta)
      metadata_rows[[pair_counter]] <- data.table(
        run_order = pair_counter,
        pair_tag = current_row$pair_tag,
        regime = current_row$regime,
        genus = current_row$genus,
        ggdc_f2_ref = current_row$ggdc_f2_ref,
        perturbation_group = spec_item$group,
        perturbation_level = spec_item$level,
        query_n_contigs = query_n_contigs,
        query_n50_kb = round(query_n50 / 1e3, 2)
      )
    }
  }

  congeneric_manifest_path <- file.path(temp_scratch, "congeneric_stress_manifest.tsv")
  congeneric_out_path <- file.path(temp_scratch, "congeneric_stress_out.tsv")
  fwrite(rbindlist(manifest_rows), congeneric_manifest_path, sep = "\t")

  cat(sprintf("[Experiment C] Running dddh batch on %d congeneric stress-test pairs...\n", length(manifest_rows)))
  dddh_exit <- system2(
    "dddh",
    args = c(
      "batch", "--manifest-in", congeneric_manifest_path,
      "--out", congeneric_out_path,
      "--preset", "ggdc3", "--calibrate", "--ani", "--bootstrap", "0",
      "--jobs", "18", "--threads-per-blast", "1", "--no-cache"
    ),
    stdout = FALSE,
    stderr = FALSE
  )
  stopifnot(dddh_exit == 0L)

  stress_raw_dddh <- fread(congeneric_out_path)
  stress_metadata <- rbindlist(metadata_rows)
  stopifnot(nrow(stress_raw_dddh) == nrow(stress_metadata))

  stress_combined <- cbind(
    stress_metadata,
    stress_raw_dddh[, .(
      d0, d4, d6, mean_cov,
      dddh_f1_pct, dddh_f2_pct, dddh_f3_pct,
      skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref),
      status, qc_flags
    )]
  )

  # Join unperturbed baseline per pair_tag to compute exact perturbation deltas
  baseline_ref <- stress_combined[
    perturbation_group == "Baseline",
    .(
      pair_tag,
      base_d0 = d0, base_d4 = d4, base_d6 = d6,
      base_f1 = dddh_f1_pct, base_f2 = dddh_f2_pct, base_f3 = dddh_f3_pct,
      base_same70 = dddh_f2_pct >= 70.0
    )
  ]
  stress_combined <- merge(stress_combined, baseline_ref, by = "pair_tag", sort = FALSE)
  setorder(stress_combined, run_order)
  stress_combined[, delta_d0 := d0 - base_d0]
  stress_combined[, delta_d4 := d4 - base_d4]
  stress_combined[, delta_d6 := d6 - base_d6]
  stress_combined[, delta_f1_pp := dddh_f1_pct - base_f1]
  stress_combined[, delta_f2_pp := dddh_f2_pct - base_f2]
  stress_combined[, delta_f3_pp := dddh_f3_pct - base_f3]
  stress_combined[, flipped_70_call := (dddh_f2_pct >= 70.0) != base_same70]
  fwrite(stress_combined, file.path(output_directory, "insilico_stress_raw_results.tsv"), sep = "\t")

  stress_summary <- stress_combined[
    perturbation_group != "Baseline",
    .(
      n_pairs = .N,
      median_n50_kb = round(stats::median(query_n50_kb), 1),
      mean_abs_delta_d4 = round(mean(abs(delta_d4)), 5),
      max_abs_delta_d4 = round(max(abs(delta_d4)), 5),
      mean_abs_delta_f2_pp = round(mean(abs(delta_f2_pp)), 3),
      max_abs_delta_f2_pp = round(max(abs(delta_f2_pp)), 3),
      mean_abs_delta_f1_pp = round(mean(abs(delta_f1_pp)), 3),
      max_abs_delta_f1_pp = round(max(abs(delta_f1_pp)), 3),
      mean_abs_delta_f3_pp = round(mean(abs(delta_f3_pp)), 3),
      max_abs_delta_f3_pp = round(max(abs(delta_f3_pp)), 3),
      flips_70_count = sum(flipped_70_call)
    ),
    by = .(perturbation_group, perturbation_level)
  ]
  fwrite(stress_summary, file.path(output_directory, "insilico_stress_summary_by_perturbation.tsv"), sep = "\t")

  # Mobile-element 50 kb shared spike-in test on 2 unrelated cross-genus pairs
  shared_mobile_element <- generate_synthetic_mobile_element(element_length = 50000L, random_seed = 20261215L)
  mobile_manifest_rows <- list()
  mobile_meta_rows <- list()
  mobile_idx <- 0L

  for (pair_index in seq_len(nrow(unrelated_pairs))) {
    current_unrel <- unrelated_pairs[pair_index]
    # Unperturbed control
    mobile_idx <- mobile_idx + 1L
    mobile_manifest_rows[[mobile_idx]] <- data.table(fasta_a = current_unrel$query_fasta, fasta_b = current_unrel$ref_fasta)
    mobile_meta_rows[[mobile_idx]] <- data.table(pair_tag = current_unrel$pair_tag, condition = "Unperturbed unrelated control")

    # 50 kb identical mobile element spiked into BOTH genomes
    spiked_query_path <- file.path(temp_scratch, sprintf("spiked_q_%d.fna", pair_index))
    spiked_ref_path <- file.path(temp_scratch, sprintf("spiked_r_%d.fna", pair_index))
    write_fasta_contigs(c(load_cached_contigs(current_unrel$query_fasta), shared_mobile_element), spiked_query_path, header_prefix = "spq")
    write_fasta_contigs(c(load_cached_contigs(current_unrel$ref_fasta), shared_mobile_element), spiked_ref_path, header_prefix = "spr")
    mobile_idx <- mobile_idx + 1L
    mobile_manifest_rows[[mobile_idx]] <- data.table(fasta_a = spiked_query_path, fasta_b = spiked_ref_path)
    mobile_meta_rows[[mobile_idx]] <- data.table(pair_tag = current_unrel$pair_tag, condition = "Shared 50 kb identical plasmid spike-in")
  }

  mobile_manifest_path <- file.path(temp_scratch, "mobile_manifest.tsv")
  fwrite(rbindlist(mobile_manifest_rows), mobile_manifest_path, sep = "\t")

  mobile_unpref_out <- file.path(temp_scratch, "mobile_unpref.tsv")
  mobile_pref_out <- file.path(temp_scratch, "mobile_pref.tsv")

  exit_unpref <- system2(
    "dddh",
    args = c("batch", "--manifest-in", mobile_manifest_path, "--out", mobile_unpref_out,
             "--preset", "ggdc3", "--calibrate", "--ani", "--bootstrap", "0", "--jobs", "4", "--no-cache"),
    stdout = FALSE, stderr = FALSE
  )
  exit_pref <- system2(
    "dddh",
    args = c("batch", "--manifest-in", mobile_manifest_path, "--out", mobile_pref_out,
             "--preset", "ggdc3", "--calibrate", "--ani", "--bootstrap", "0",
             "--prefilter-ani", "80.0", "--prefilter-af", "5.0", "--jobs", "4", "--no-cache"),
    stdout = FALSE, stderr = FALSE
  )
  stopifnot(exit_unpref == 0L, exit_pref == 0L)

  mobile_meta <- rbindlist(mobile_meta_rows)
  mobile_unpref_dt <- cbind(
    mobile_meta[, .(pair_tag, condition, run_mode = "Unprefiltered")],
    fread(mobile_unpref_out)[, .(d0, d4, d6, mean_cov, dddh_f1_pct, dddh_f2_pct, dddh_f3_pct, skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref), status, qc_flags)]
  )
  mobile_pref_dt <- cbind(
    mobile_meta[, .(pair_tag, condition, run_mode = "Prefiltered (ANI>=80, AF>=5)")],
    fread(mobile_pref_out)[, .(d0, d4, d6, mean_cov, dddh_f1_pct, dddh_f2_pct, dddh_f3_pct, skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref), status, qc_flags)]
  )
  mobile_results <- rbindlist(list(mobile_unpref_dt, mobile_pref_dt))
  fwrite(mobile_results, file.path(output_directory, "mobile_element_guardrail_results.tsv"), sep = "\t")

  # Evaluate adopt/drop criteria
  f2_frag_max <- stress_summary[perturbation_group == "Fragmentation", max(max_abs_delta_f2_pp)]
  f1_frag_max <- stress_summary[perturbation_group == "Fragmentation", max(max_abs_delta_f1_pp)]
  f2_incomp_max <- stress_summary[perturbation_group == "Incompleteness", max(max_abs_delta_f2_pp)]
  f1_incomp_max <- stress_summary[perturbation_group == "Incompleteness", max(max_abs_delta_f1_pp)]
  f2_contam_max <- stress_summary[perturbation_group == "Contamination", max(max_abs_delta_f2_pp)]
  f1_contam_max <- stress_summary[perturbation_group == "Contamination", max(max_abs_delta_f1_pp)]
  spiked_unpref_flagged <- all(grepl("LOW_COVERAGE_D4_UNRELIABLE", mobile_unpref_dt[condition != "Unperturbed unrelated control", qc_flags], fixed = TRUE))
  spiked_pref_blocked <- all(mobile_pref_dt[condition != "Unperturbed unrelated control", status] != "OK")

  summary_payload <- list(
    total_flips_70_across_48_perturbed_pairs = sum(stress_summary$flips_70_count),
    fragmentation_max_abs_delta_f2_pp = f2_frag_max,
    fragmentation_max_abs_delta_f1_pp = f1_frag_max,
    incompleteness_max_abs_delta_f2_pp = f2_incomp_max,
    incompleteness_max_abs_delta_f1_pp = f1_incomp_max,
    contamination_max_abs_delta_f2_pp = f2_contam_max,
    contamination_max_abs_delta_f1_pp = f1_contam_max,
    mobile_element_spiked_flagged_unpref = spiked_unpref_flagged,
    mobile_element_spiked_blocked_pref = spiked_pref_blocked,
    adopt_for_main_results = (f2_incomp_max < f1_incomp_max) && spiked_unpref_flagged && spiked_pref_blocked
  )
  jsonlite::write_json(summary_payload, file.path(output_directory, "experiment_c_summary.json"), pretty = TRUE, auto_unbox = TRUE)

  cat("=== EXPERIMENT C COMPLETE ===\n")
  cat("\n--- Perturbation Summary ---\n")
  print(stress_summary)
  cat("\n--- Mobile-Element 50 kb Spike-In Guardrail Results ---\n")
  print(mobile_results)
}

main()
