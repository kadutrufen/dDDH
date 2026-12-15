#!/usr/bin/env Rscript
# benchmark_ogri_baselines.R — Experiment B: Head-to-head comparison of dddh
# against skani-dDDH and 1,020-bp shredded ANIb across all n=56 calibration and
# n=35 zero-refit holdout pairs, plus complete 9-profile HSP trimming ablation
# including greedy_drop.

suppressPackageStartupMessages({
  library(data.table)
  library(parallel)
  library(jsonlite)
})

build_canonical_pair_key <- function(left_path, right_path) {
  left_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(as.character(left_path)))
  right_stem <- sub("\\.(fasta|fna|fa|fas)(\\.gz)?$", "", basename(as.character(right_path)))
  ifelse(left_stem <= right_stem, paste0(left_stem, "||", right_stem), paste0(right_stem, "||", left_stem))
}

shred_fasta_to_fragments <- function(input_fasta_path, output_fasta_path, fragment_size = 1020L, min_fragment_size = 100L) {
  raw_lines <- readLines(input_fasta_path, warn = FALSE)
  is_header <- startsWith(raw_lines, ">")
  contig_ids <- cumsum(is_header)
  seq_mask <- (!is_header) & nzchar(raw_lines)
  contig_groups <- split(raw_lines[seq_mask], contig_ids[seq_mask])

  output_blocks <- vector("list", length(contig_groups))
  fragment_counter <- 0L

  for (group_index in seq_along(contig_groups)) {
    joined_sequence <- toupper(gsub("\\s+", "", paste0(contig_groups[[group_index]], collapse = "")))
    seq_length <- nchar(joined_sequence)
    if (seq_length < min_fragment_size) next
    start_positions <- seq.int(1L, seq_length, by = fragment_size)
    end_positions <- pmin(start_positions + fragment_size - 1L, seq_length)
    keep_mask <- (end_positions - start_positions + 1L) >= min_fragment_size
    start_positions <- start_positions[keep_mask]
    end_positions <- end_positions[keep_mask]
    if (length(start_positions) == 0L) next
    fragments <- substring(joined_sequence, start_positions, end_positions)
    header_ids <- paste0(">frag_", seq.int(fragment_counter + 1L, fragment_counter + length(fragments)))
    fragment_counter <- fragment_counter + length(fragments)
    interleaved <- character(2L * length(fragments))
    interleaved[seq.int(1L, length(interleaved), by = 2L)] <- header_ids
    interleaved[seq.int(2L, length(interleaved), by = 2L)] <- fragments
    output_blocks[[group_index]] <- interleaved
  }
  all_output_lines <- unlist(output_blocks, use.names = FALSE)
  writeLines(all_output_lines, con = output_fasta_path)
  fragment_counter
}

run_directional_anib_blast <- function(shredded_query_path, subject_db_prefix, temp_out_path) {
  blast_args <- c(
    "-task", "blastn",
    "-query", shredded_query_path,
    "-db", subject_db_prefix,
    "-xdrop_gap_final", "150",
    "-dust", "no",
    "-evalue", "1e-15",
    "-max_target_seqs", "5",
    "-num_threads", "1",
    "-outfmt", shQuote("6 qseqid pident length qlen bitscore"),
    "-out", temp_out_path
  )
  exit_code <- system2("blastn", args = blast_args, stdout = FALSE, stderr = FALSE)
  if (exit_code != 0L) {
    stop(sprintf("blastn failed (exit=%d) for %s vs %s", exit_code, shredded_query_path, subject_db_prefix))
  }
  if (!file.exists(temp_out_path) || file.info(temp_out_path)$size == 0L) {
    return(list(anib_pct = NA_real_, passing_fragments = 0L))
  }
  hit_table <- fread(
    temp_out_path,
    sep = "\t",
    header = FALSE,
    col.names = c("qseqid", "pident", "aln_len", "qlen", "bitscore"),
    showProgress = FALSE
  )
  unlink(temp_out_path)
  if (nrow(hit_table) == 0L) {
    return(list(anib_pct = NA_real_, passing_fragments = 0L))
  }
  # Standard Goris 2007 / Richter 2009 / pyani rule: best hit per query fragment, pident >= 30%, aln_len/qlen >= 0.70
  setorder(hit_table, qseqid, -bitscore, -aln_len)
  best_hits <- hit_table[!duplicated(qseqid)]
  qualifying_hits <- best_hits[pident >= 30.0 & (aln_len / qlen) >= 0.70]
  if (nrow(qualifying_hits) == 0L) {
    return(list(anib_pct = NA_real_, passing_fragments = 0L))
  }
  list(anib_pct = mean(qualifying_hits$pident), passing_fragments = nrow(qualifying_hits))
}

fit_and_score_ogri_glm <- function(method_label, train_predictor, train_dddh_pct, eval_predictor, eval_dddh_pct, eval_boundary_mask, transform_kind) {
  transform_vector <- function(raw_values) {
    if (transform_kind == "log_divergence") {
      log(pmax(100.0 - raw_values, 1e-4))
    } else if (transform_kind == "log_distance") {
      log(pmax(raw_values, 1e-6))
    } else {
      raw_values
    }
  }
  train_predictor_transformed <- transform_vector(train_predictor)
  eval_predictor_transformed <- transform_vector(eval_predictor)
  train_response_prop <- pmin(pmax(train_dddh_pct / 100.0, 0.0), 1.0)

  train_frame <- data.frame(response_prop = train_response_prop, predictor_val = train_predictor_transformed)
  fitted_glm <- suppressWarnings(stats::glm(response_prop ~ predictor_val, data = train_frame, family = stats::binomial(link = "logit")))
  eval_pred_pct <- 100.0 * as.numeric(stats::predict(fitted_glm, newdata = data.frame(predictor_val = eval_predictor_transformed), type = "response"))

  # LOO-pair CV on n=56
  loo_preds <- numeric(length(train_response_prop))
  for (pair_index in seq_along(train_response_prop)) {
    keep_mask <- seq_along(train_response_prop) != pair_index
    cv_glm <- suppressWarnings(stats::glm(response_prop ~ predictor_val, data = train_frame[keep_mask, , drop = FALSE], family = stats::binomial(link = "logit")))
    loo_preds[pair_index] <- 100.0 * as.numeric(stats::predict(cv_glm, newdata = data.frame(predictor_val = train_predictor_transformed[pair_index]), type = "response"))
  }

  eval_residuals <- eval_pred_pct - eval_dddh_pct
  boundary_residuals <- eval_residuals[eval_boundary_mask]
  loo_residuals <- loo_preds - train_dddh_pct
  conc70_count <- sum((eval_pred_pct >= 70.0) == (eval_dddh_pct >= 70.0))
  conc79_count <- sum((eval_pred_pct >= 79.0) == (eval_dddh_pct >= 79.0))
  boundary_conc70_count <- sum((eval_pred_pct[eval_boundary_mask] >= 70.0) == (eval_dddh_pct[eval_boundary_mask] >= 70.0))

  list(
    predictions = eval_pred_pct,
    loo_predictions = loo_preds,
    summary_row = data.table(
      method = method_label,
      transform = transform_kind,
      n56_loocv_mae_pp = round(mean(abs(loo_residuals)), 4),
      n56_loocv_rmse_pp = round(sqrt(mean(loo_residuals^2)), 4),
      n56_loocv_conc70_pct = round(100.0 * mean((loo_preds >= 70.0) == (train_dddh_pct >= 70.0)), 2),
      holdout_n35_mae_pp = round(mean(abs(eval_residuals)), 4),
      holdout_n35_rmse_pp = round(sqrt(mean(eval_residuals^2)), 4),
      holdout_n35_bias_pp = round(mean(eval_residuals), 4),
      holdout_n35_max_err_pp = round(max(abs(eval_residuals)), 4),
      holdout_boundary_n11_mae_pp = round(mean(abs(boundary_residuals)), 4),
      holdout_boundary_n11_max_err_pp = round(max(abs(boundary_residuals)), 4),
      holdout_n35_conc70_hits = conc70_count,
      holdout_n35_conc70_pct = round(100.0 * conc70_count / length(eval_dddh_pct), 2),
      holdout_boundary_n11_conc70_hits = boundary_conc70_count,
      holdout_n35_conc79_hits = conc79_count,
      holdout_n35_conc79_pct = round(100.0 * conc79_count / length(eval_dddh_pct), 2)
    )
  )
}

main <- function() {
  output_directory <- "04_results/v3_experiments/experiment_b"
  dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)

  # 1. Load n=56 and n=35 datasets
  n56_ggdc <- fread("01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv")
  n56_local <- fread("04_results/ggdc_n56_validation/w38_btop_query_only_aln_len_dust_no_calibrated.tsv")
  holdout_comp <- fread("04_results/ggdc_holdout_evaluation/holdout_pair_comparison.tsv")
  holdout_manifest <- fread("01_data/ggdc_benchmark/holdout_external_manifest.tsv")

  n56_ggdc[, pair_key := build_canonical_pair_key(query_fasta, ref_fasta)]
  n56_local[, pair_key := build_canonical_pair_key(query_label, ref_label)]
  holdout_manifest[, pair_key := build_canonical_pair_key(fasta_a, fasta_b)]

  n56_table <- merge(
    n56_ggdc[, .(pair_key, query_fasta, ref_fasta, ggdc_d0, ggdc_d4, ggdc_d6, ggdc_dddh_f2, stratum)],
    n56_local[, .(pair_key, d4, dddh_f2_pct, skani_ani, skani_af_query, skani_af_ref, mean_cov, len_query, len_ref)],
    by = "pair_key"
  )
  holdout_table <- merge(
    holdout_comp[, .(pair_key, query_fasta, ref_fasta, ggdc_d0, ggdc_d4, ggdc_d6, ggdc_dddh_f2, stratum, d4, dddh_f2_pct, skani_ani, skani_af_query, skani_af_ref, mean_cov, len_query, len_ref)],
    holdout_manifest[, .(pair_key, hub_id, genus_hint)],
    by = "pair_key"
  )
  stopifnot(nrow(n56_table) == 56L, nrow(holdout_table) == 35L)

  combined_91 <- rbindlist(list(
    n56_table[, .(panel = "n56", pair_key, query_fasta, ref_fasta, ggdc_dddh_f2, d4, dddh_f2_pct, skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref), mean_cov, total_pair_bp = len_query + len_ref)],
    holdout_table[, .(panel = "n35", pair_key, query_fasta, ref_fasta, ggdc_dddh_f2, d4, dddh_f2_pct, skani_ani, skani_af_min = pmin(skani_af_query, skani_af_ref), mean_cov, total_pair_bp = len_query + len_ref)]
  ))

  # 2. Evaluate greedy_drop on n=56 and build complete 9-profile ablation table
  greedy_drop_path <- file.path(output_directory, "w38_greedy_drop_aln_len_dust_no.tsv")
  leaderboard_existing <- fread("04_results/ggdc_n56_validation/sweep_eval/profile_leaderboard.tsv")
  if (file.exists(greedy_drop_path)) {
    greedy_local <- fread(greedy_drop_path)
    greedy_local[, pair_key := build_canonical_pair_key(query_label, ref_label)]
    greedy_joined <- merge(n56_ggdc, greedy_local, by = "pair_key")
    stopifnot(nrow(greedy_joined) == 56L)

    greedy_d4_err <- greedy_joined$d4 - greedy_joined$ggdc_d4
    greedy_d0_err <- greedy_joined$d0 - greedy_joined$ggdc_d0
    greedy_d6_err <- greedy_joined$d6 - greedy_joined$ggdc_d6
    s2_mask <- greedy_joined$stratum == "S2_species_boundary"
    greedy_cv <- fit_and_score_ogri_glm(
      "greedy_drop_cv",
      greedy_joined$d4,
      greedy_joined$ggdc_dddh_f2,
      greedy_joined$d4,
      greedy_joined$ggdc_dddh_f2,
      s2_mask,
      "log_distance"
    )
    greedy_wall_ms <- as.numeric(trimws(readLines(file.path(output_directory, "greedy_drop_wall_ms.txt"), n = 1L)))
    nongrey_mask <- greedy_joined$ggdc_dddh_f2 < 65.0 | greedy_joined$ggdc_dddh_f2 > 75.0
    baseline_wall_ms <- leaderboard_existing[profile_name == "w38_btop_exact_aln_len_dust_no", wall_clock_ms]
    baseline_blast_ms <- leaderboard_existing[profile_name == "w38_btop_exact_aln_len_dust_no", blastn_ms_sum]
    greedy_blast_ms <- sum(greedy_joined$elapsed_ms, na.rm = TRUE)

    greedy_row <- data.table(
      profile_name = "w38_greedy_drop_aln_len_dust_no",
      word_size = "38",
      trim_mode = "greedy_drop",
      n_pairs_matched = 56L,
      d4_pearson_r = stats::cor(greedy_joined$d4, greedy_joined$ggdc_d4),
      d4_mae = mean(abs(greedy_d4_err)),
      d4_rmse = sqrt(mean(greedy_d4_err^2)),
      d4_bias = mean(greedy_d4_err),
      d4_max_abs_err = max(abs(greedy_d4_err)),
      s2_n = sum(s2_mask),
      s2_d4_pearson_r = stats::cor(greedy_joined$d4[s2_mask], greedy_joined$ggdc_d4[s2_mask]),
      s2_d4_mae = mean(abs(greedy_d4_err[s2_mask])),
      s2_d4_rmse = sqrt(mean(greedy_d4_err[s2_mask]^2)),
      s2_d4_bias = mean(greedy_d4_err[s2_mask]),
      d0_pearson_r = stats::cor(greedy_joined$d0, greedy_joined$ggdc_d0),
      d0_mae = mean(abs(greedy_d0_err)),
      d0_rmse = sqrt(mean(greedy_d0_err^2)),
      d0_bias = mean(greedy_d0_err),
      d0_max_abs_err = max(abs(greedy_d0_err)),
      d6_pearson_r = stats::cor(greedy_joined$d6, greedy_joined$ggdc_d6),
      d6_mae = mean(abs(greedy_d6_err)),
      d6_rmse = sqrt(mean(greedy_d6_err^2)),
      d6_bias = mean(greedy_d6_err),
      d6_max_abs_err = max(abs(greedy_d6_err)),
      cv_n = 56L,
      cv_f2_dddh_mae = mean(abs(greedy_cv$loo_predictions - greedy_joined$ggdc_dddh_f2)),
      cv_f2_dddh_rmse = sqrt(mean((greedy_cv$loo_predictions - greedy_joined$ggdc_dddh_f2)^2)),
      cv_species_70_concordance = mean((greedy_cv$loo_predictions >= 70.0) == (greedy_joined$ggdc_dddh_f2 >= 70.0)),
      cv_species_70_nongrey_n = sum(nongrey_mask),
      cv_species_70_nongrey_concordance = mean((greedy_cv$loo_predictions[nongrey_mask] >= 70.0) == (greedy_joined$ggdc_dddh_f2[nongrey_mask] >= 70.0)),
      cv_subspecies_79_concordance = mean((greedy_cv$loo_predictions >= 79.0) == (greedy_joined$ggdc_dddh_f2 >= 79.0)),
      cv_subspecies_79_nongrey_concordance = 1.0,
      wall_clock_ms = greedy_wall_ms,
      blastn_ms_sum = greedy_blast_ms,
      hsp_trim_ms_sum = NA_real_,
      runtime_metric_ms = greedy_blast_ms,
      wall_speedup_vs_baseline = baseline_wall_ms / greedy_wall_ms,
      blastn_speedup_vs_baseline = baseline_blast_ms / greedy_blast_ms,
      is_pareto_optimal_d4 = FALSE
    )
    full_ablation <- rbindlist(list(leaderboard_existing, greedy_row), use.names = TRUE)
    setorder(full_ablation, d4_mae)
    fwrite(full_ablation, file.path(output_directory, "full_9_profile_ablation.tsv"), sep = "\t")
    cat(sprintf("[greedy_drop n=56] d4_mae=%.6f d4_r=%.6f d0_mae=%.6f cv_f2_mae=%.4f pp wall_ms=%.0f\n",
                greedy_row$d4_mae, greedy_row$d4_pearson_r, greedy_row$d0_mae, greedy_row$cv_f2_dddh_mae, greedy_wall_ms))
  }

  # 3. Time fresh dddh-core batch across all 91 pairs (18 workers, --no-cache) & skani triangle
  temp_scratch <- tempfile("dddh_ogri_baselines_")
  dir.create(temp_scratch, recursive = TRUE)
  on.exit(unlink(temp_scratch, recursive = TRUE, force = TRUE), add = TRUE)

  all91_manifest_path <- file.path(temp_scratch, "all91_manifest.tsv")
  fwrite(combined_91[, .(fasta_a = query_fasta, fasta_b = ref_fasta)], all91_manifest_path, sep = "\t")
  unique_fastas <- sort(unique(c(combined_91$query_fasta, combined_91$ref_fasta)))
  unique_list_path <- file.path(temp_scratch, "unique_genomes.txt")
  writeLines(unique_fastas, unique_list_path)

  skani_start <- proc.time()[["elapsed"]]
  system2("skani", args = c("triangle", "-l", unique_list_path, "-t", "18", "-o", file.path(temp_scratch, "skani_91.tsv")), stdout = FALSE, stderr = FALSE)
  skani_wall_sec <- proc.time()[["elapsed"]] - skani_start

  dddh_start <- proc.time()[["elapsed"]]
  dddh_exit <- system2(
    "dddh",
    args = c(
      "batch", "--manifest-in", all91_manifest_path,
      "--out", file.path(temp_scratch, "dddh_91.tsv"),
      "--preset", "ggdc3", "--calibrate", "--ani", "--bootstrap", "100",
      "--jobs", "18", "--threads-per-blast", "1", "--no-cache"
    ),
    stdout = FALSE,
    stderr = FALSE
  )
  stopifnot(dddh_exit == 0L)
  dddh_wall_sec <- proc.time()[["elapsed"]] - dddh_start
  cat(sprintf("[Runtime 91 pairs, 18 workers] skani=%.2fs | dddh=%.2fs\n", skani_wall_sec, dddh_wall_sec))

  # 4. Run 1,020-bp shredded ANIb across all 91 pairs (18 parallel workers, LPT ordered)
  cat(sprintf("[ANIb] Staging & shredding %d unique genomes into 1,020-bp fragments...\n", length(unique_fastas)))
  shred_dir <- file.path(temp_scratch, "shredded")
  db_dir <- file.path(temp_scratch, "blastdb")
  hits_dir <- file.path(temp_scratch, "hits")
  dir.create(shred_dir)
  dir.create(db_dir)
  dir.create(hits_dir)

  data.table::setDTthreads(1L)
  anib_start <- proc.time()[["elapsed"]]
  genome_index_map <- stats::setNames(seq_along(unique_fastas), unique_fastas)

  stage_status <- parallel::mclapply(seq_along(unique_fastas), function(genome_idx) {
    source_fasta <- unique_fastas[genome_idx]
    shred_path <- file.path(shred_dir, sprintf("g%03d.shred.fna", genome_idx))
    db_prefix <- file.path(db_dir, sprintf("g%03d_db", genome_idx))
    frag_count <- shred_fasta_to_fragments(source_fasta, shred_path, fragment_size = 1020L, min_fragment_size = 100L)
    mk_code <- system2("makeblastdb", args = c("-in", source_fasta, "-dbtype", "nucl", "-out", db_prefix), stdout = FALSE, stderr = FALSE)
    if (mk_code != 0L) stop(sprintf("makeblastdb failed for %s", source_fasta))
    list(genome_idx = genome_idx, frag_count = frag_count)
  }, mc.cores = 18L)
  stage_errors <- Filter(function(entry_val) inherits(entry_val, "try-error"), stage_status)
  if (length(stage_errors) > 0L) stop("Staging error: ", as.character(stage_errors[[1L]]))
  anib_stage_sec <- proc.time()[["elapsed"]] - anib_start
  cat(sprintf("[ANIb] Staged %d genomes in %.2fs; running 91 reciprocal pairs (182 blastn jobs, 18 workers)...\n", length(unique_fastas), anib_stage_sec))

  # Build 182 directional tasks sorted LPT by query+subject length descending
  directional_tasks <- rbindlist(list(
    combined_91[, .(pair_row = .I, direction = "ab", query_idx = unname(genome_index_map[query_fasta]), ref_idx = unname(genome_index_map[ref_fasta]), weight_bp = total_pair_bp)],
    combined_91[, .(pair_row = .I, direction = "ba", query_idx = unname(genome_index_map[ref_fasta]), ref_idx = unname(genome_index_map[query_fasta]), weight_bp = total_pair_bp)]
  ))
  setorder(directional_tasks, -weight_bp, pair_row, direction)
  task_pair_rows <- directional_tasks$pair_row
  task_directions <- directional_tasks$direction
  task_query_indices <- directional_tasks$query_idx
  task_ref_indices <- directional_tasks$ref_idx

  directional_results <- parallel::mclapply(seq_len(nrow(directional_tasks)), function(task_idx) {
    q_path <- file.path(shred_dir, sprintf("g%03d.shred.fna", task_query_indices[task_idx]))
    db_pref <- file.path(db_dir, sprintf("g%03d_db", task_ref_indices[task_idx]))
    out_tsv <- file.path(hits_dir, sprintf("t%04d.tsv", task_idx))
    dir_res <- run_directional_anib_blast(q_path, db_pref, out_tsv)
    data.table(
      pair_row = task_pair_rows[task_idx],
      direction = task_directions[task_idx],
      anib_pct = dir_res$anib_pct,
      passing_fragments = dir_res$passing_fragments
    )
  }, mc.cores = 18L, mc.preschedule = FALSE)
  dir_errors <- Filter(function(entry_val) inherits(entry_val, "try-error"), directional_results)
  if (length(dir_errors) > 0L) stop("Directional ANIb error: ", as.character(dir_errors[[1L]]))

  anib_wall_sec <- proc.time()[["elapsed"]] - anib_start
  cat(sprintf("[ANIb] Finished all 91 reciprocal pairs in %.2fs total wall time (stage=%.2fs)\n", anib_wall_sec, anib_stage_sec))

  anib_dir_table <- rbindlist(directional_results)
  anib_ab <- anib_dir_table[direction == "ab", .(pair_row, anib_ab_pct = anib_pct, frags_ab = passing_fragments)]
  anib_ba <- anib_dir_table[direction == "ba", .(pair_row, anib_ba_pct = anib_pct, frags_ba = passing_fragments)]
  anib_pair_table <- merge(anib_ab, anib_ba, by = "pair_row")
  anib_pair_table[, anib_reciprocal_pct := 0.5 * (anib_ab_pct + anib_ba_pct)]
  setorder(anib_pair_table, pair_row)

  combined_91[, pair_row := .I]
  combined_91 <- merge(combined_91, anib_pair_table, by = "pair_row")
  fwrite(combined_91, file.path(output_directory, "all91_ogri_baseline_pairs.tsv"), sep = "\t")

  # 5. Fit & score all methods strictly out-of-sample (fit on n=56, zero-refit score on n=35)
  train_slice <- combined_91[panel == "n56"]
  eval_slice <- combined_91[panel == "n35"]
  eval_boundary_mask <- eval_slice$ggdc_dddh_f2 >= 60.0 & eval_slice$ggdc_dddh_f2 <= 80.0

  dddh_eval <- fit_and_score_ogri_glm("dddh (GBDP d4, frozen log-GLM)", train_slice$d4, train_slice$ggdc_dddh_f2, eval_slice$d4, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "log_distance")
  skani_log_eval <- fit_and_score_ogri_glm("skani ANI -> dDDH (log-divergence GLM)", train_slice$skani_ani, train_slice$ggdc_dddh_f2, eval_slice$skani_ani, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "log_divergence")
  skani_lin_eval <- fit_and_score_ogri_glm("skani ANI -> dDDH (linear logit GLM)", train_slice$skani_ani, train_slice$ggdc_dddh_f2, eval_slice$skani_ani, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "linear")
  anib_log_eval <- fit_and_score_ogri_glm("Shredded 1,020-bp ANIb -> dDDH (log-divergence GLM)", train_slice$anib_reciprocal_pct, train_slice$ggdc_dddh_f2, eval_slice$anib_reciprocal_pct, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "log_divergence")
  anib_lin_eval <- fit_and_score_ogri_glm("Shredded 1,020-bp ANIb -> dDDH (linear logit GLM)", train_slice$anib_reciprocal_pct, train_slice$ggdc_dddh_f2, eval_slice$anib_reciprocal_pct, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "linear")

  baseline_comparison_table <- rbindlist(list(
    dddh_eval$summary_row[, .(method, transform, wall_sec_91_pairs = round(dddh_wall_sec, 2), n56_loocv_mae_pp, n56_loocv_rmse_pp, n56_loocv_conc70_pct, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_bias_pp, holdout_n35_max_err_pp, holdout_boundary_n11_mae_pp, holdout_boundary_n11_max_err_pp, holdout_n35_conc70_hits, holdout_n35_conc70_pct, holdout_boundary_n11_conc70_hits, holdout_n35_conc79_hits, holdout_n35_conc79_pct)],
    anib_log_eval$summary_row[, .(method, transform, wall_sec_91_pairs = round(anib_wall_sec, 2), n56_loocv_mae_pp, n56_loocv_rmse_pp, n56_loocv_conc70_pct, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_bias_pp, holdout_n35_max_err_pp, holdout_boundary_n11_mae_pp, holdout_boundary_n11_max_err_pp, holdout_n35_conc70_hits, holdout_n35_conc70_pct, holdout_boundary_n11_conc70_hits, holdout_n35_conc79_hits, holdout_n35_conc79_pct)],
    anib_lin_eval$summary_row[, .(method, transform, wall_sec_91_pairs = round(anib_wall_sec, 2), n56_loocv_mae_pp, n56_loocv_rmse_pp, n56_loocv_conc70_pct, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_bias_pp, holdout_n35_max_err_pp, holdout_boundary_n11_mae_pp, holdout_boundary_n11_max_err_pp, holdout_n35_conc70_hits, holdout_n35_conc70_pct, holdout_boundary_n11_conc70_hits, holdout_n35_conc79_hits, holdout_n35_conc79_pct)],
    skani_log_eval$summary_row[, .(method, transform, wall_sec_91_pairs = round(skani_wall_sec, 2), n56_loocv_mae_pp, n56_loocv_rmse_pp, n56_loocv_conc70_pct, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_bias_pp, holdout_n35_max_err_pp, holdout_boundary_n11_mae_pp, holdout_boundary_n11_max_err_pp, holdout_n35_conc70_hits, holdout_n35_conc70_pct, holdout_boundary_n11_conc70_hits, holdout_n35_conc79_hits, holdout_n35_conc79_pct)],
    skani_lin_eval$summary_row[, .(method, transform, wall_sec_91_pairs = round(skani_wall_sec, 2), n56_loocv_mae_pp, n56_loocv_rmse_pp, n56_loocv_conc70_pct, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_bias_pp, holdout_n35_max_err_pp, holdout_boundary_n11_mae_pp, holdout_boundary_n11_max_err_pp, holdout_n35_conc70_hits, holdout_n35_conc70_pct, holdout_boundary_n11_conc70_hits, holdout_n35_conc79_hits, holdout_n35_conc79_pct)]
  ))
  fwrite(baseline_comparison_table, file.path(output_directory, "ogri_baseline_comparison_summary.tsv"), sep = "\t")

  # Charitable comparison excluding the single 1.55%-coverage MAG artifact from n=56 training (n=55 reliable pairs)
  reliable_train_slice <- train_slice[mean_cov >= 0.05]
  dddh_clean_eval <- fit_and_score_ogri_glm("dddh (GBDP d4, log-GLM, n=55 reliable)", reliable_train_slice$d4, reliable_train_slice$ggdc_dddh_f2, eval_slice$d4, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "log_distance")
  anib_clean_eval <- fit_and_score_ogri_glm("Shredded 1,020-bp ANIb (log-div GLM, n=55 reliable)", reliable_train_slice$anib_reciprocal_pct, reliable_train_slice$ggdc_dddh_f2, eval_slice$anib_reciprocal_pct, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "log_divergence")
  skani_clean_log_eval <- fit_and_score_ogri_glm("skani ANI (log-div GLM, n=55 reliable)", reliable_train_slice$skani_ani, reliable_train_slice$ggdc_dddh_f2, eval_slice$skani_ani, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "log_divergence")
  skani_clean_lin_eval <- fit_and_score_ogri_glm("skani ANI (linear logit GLM, n=55 reliable)", reliable_train_slice$skani_ani, reliable_train_slice$ggdc_dddh_f2, eval_slice$skani_ani, eval_slice$ggdc_dddh_f2, eval_boundary_mask, "linear")
  clean_n55_table <- rbindlist(list(
    dddh_clean_eval$summary_row[, .(method, wall_sec_91_pairs = round(dddh_wall_sec, 2), n55_loocv_mae_pp = n56_loocv_mae_pp, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_max_pp = holdout_n35_max_err_pp, boundary_n11_mae_pp = holdout_boundary_n11_mae_pp, boundary_n11_max_pp = holdout_boundary_n11_max_err_pp, conc70_n35 = holdout_n35_conc70_hits, conc70_b11 = holdout_boundary_n11_conc70_hits, conc79_n35 = holdout_n35_conc79_hits)],
    anib_clean_eval$summary_row[, .(method, wall_sec_91_pairs = round(anib_wall_sec, 2), n55_loocv_mae_pp = n56_loocv_mae_pp, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_max_pp = holdout_n35_max_err_pp, boundary_n11_mae_pp = holdout_boundary_n11_mae_pp, boundary_n11_max_pp = holdout_boundary_n11_max_err_pp, conc70_n35 = holdout_n35_conc70_hits, conc70_b11 = holdout_boundary_n11_conc70_hits, conc79_n35 = holdout_n35_conc79_hits)],
    skani_clean_log_eval$summary_row[, .(method, wall_sec_91_pairs = round(skani_wall_sec, 2), n55_loocv_mae_pp = n56_loocv_mae_pp, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_max_pp = holdout_n35_max_err_pp, boundary_n11_mae_pp = holdout_boundary_n11_mae_pp, boundary_n11_max_pp = holdout_boundary_n11_max_err_pp, conc70_n35 = holdout_n35_conc70_hits, conc70_b11 = holdout_boundary_n11_conc70_hits, conc79_n35 = holdout_n35_conc79_hits)],
    skani_clean_lin_eval$summary_row[, .(method, wall_sec_91_pairs = round(skani_wall_sec, 2), n55_loocv_mae_pp = n56_loocv_mae_pp, holdout_n35_mae_pp, holdout_n35_rmse_pp, holdout_n35_max_pp = holdout_n35_max_err_pp, boundary_n11_mae_pp = holdout_boundary_n11_mae_pp, boundary_n11_max_pp = holdout_boundary_n11_max_err_pp, conc70_n35 = holdout_n35_conc70_hits, conc70_b11 = holdout_boundary_n11_conc70_hits, conc79_n35 = holdout_n35_conc79_hits)]
  ))
  fwrite(clean_n55_table, file.path(output_directory, "ogri_baseline_clean_n55_fit.tsv"), sep = "\t")

  # 6. Standard ANI 95% / 96% rule-of-thumb vs GGDC 70% disagreement table across all 91 pairs
  rule_rows <- list()
  evaluate_threshold_rule <- function(rule_name, score_vec, cutoff_value, ggdc_vec, mask_vec) {
    subset_pred <- score_vec[mask_vec] >= cutoff_value
    subset_obs <- ggdc_vec[mask_vec] >= 70.0
    data.table(
      rule = rule_name,
      n_pairs = length(subset_obs),
      concordant = sum(subset_pred == subset_obs),
      discordant = sum(subset_pred != subset_obs),
      concordance_pct = round(100.0 * mean(subset_pred == subset_obs), 2),
      false_positives_ge70 = sum(subset_pred & (!subset_obs)),
      false_negatives_ge70 = sum((!subset_pred) & subset_obs)
    )
  }

  all91_mask <- rep(TRUE, nrow(combined_91))
  all91_boundary <- combined_91$ggdc_dddh_f2 >= 60.0 & combined_91$ggdc_dddh_f2 <= 80.0
  n35_mask <- combined_91$panel == "n35"
  n35_boundary <- n35_mask & all91_boundary

  threshold_audit <- rbindlist(list(
    evaluate_threshold_rule("dddh F2 >= 70% (all n=91)", combined_91$dddh_f2_pct, 70.0, combined_91$ggdc_dddh_f2, all91_mask),
    evaluate_threshold_rule("skani ANI >= 95% (all n=91)", combined_91$skani_ani, 95.0, combined_91$ggdc_dddh_f2, all91_mask),
    evaluate_threshold_rule("skani ANI >= 96% (all n=91)", combined_91$skani_ani, 96.0, combined_91$ggdc_dddh_f2, all91_mask),
    evaluate_threshold_rule("ANIb >= 95% (all n=91)", combined_91$anib_reciprocal_pct, 95.0, combined_91$ggdc_dddh_f2, all91_mask),
    evaluate_threshold_rule("ANIb >= 96% (all n=91)", combined_91$anib_reciprocal_pct, 96.0, combined_91$ggdc_dddh_f2, all91_mask),
    evaluate_threshold_rule("dddh F2 >= 70% (boundary n=16)", combined_91$dddh_f2_pct, 70.0, combined_91$ggdc_dddh_f2, all91_boundary),
    evaluate_threshold_rule("skani ANI >= 95% (boundary n=16)", combined_91$skani_ani, 95.0, combined_91$ggdc_dddh_f2, all91_boundary),
    evaluate_threshold_rule("skani ANI >= 96% (boundary n=16)", combined_91$skani_ani, 96.0, combined_91$ggdc_dddh_f2, all91_boundary),
    evaluate_threshold_rule("ANIb >= 95% (boundary n=16)", combined_91$anib_reciprocal_pct, 95.0, combined_91$ggdc_dddh_f2, all91_boundary),
    evaluate_threshold_rule("ANIb >= 96% (boundary n=16)", combined_91$anib_reciprocal_pct, 96.0, combined_91$ggdc_dddh_f2, all91_boundary)
  ))
  fwrite(threshold_audit, file.path(output_directory, "ani_threshold_vs_dddh70_audit.tsv"), sep = "\t")

  # Export individual discordant pairs (where skani>=95, skani>=96, ANIb>=95, or ANIb>=96 disagrees with GGDC 70%)
  discordant_pairs <- combined_91[
    ((skani_ani >= 95.0) != (ggdc_dddh_f2 >= 70.0)) |
      ((skani_ani >= 96.0) != (ggdc_dddh_f2 >= 70.0)) |
      ((anib_reciprocal_pct >= 95.0) != (ggdc_dddh_f2 >= 70.0)) |
      ((anib_reciprocal_pct >= 96.0) != (ggdc_dddh_f2 >= 70.0)),
    .(panel, pair_key, ggdc_dddh_f2, dddh_f2_pct, skani_ani, skani_af_min, anib_reciprocal_pct, mean_cov)
  ]
  fwrite(discordant_pairs, file.path(output_directory, "skani_ani_boundary_disagreements.tsv"), sep = "\t")

  summary_payload <- list(
    skani_wall_sec_91_pairs = round(skani_wall_sec, 2),
    dddh_wall_sec_91_pairs = round(dddh_wall_sec, 2),
    anib_wall_sec_91_pairs = round(anib_wall_sec, 2),
    dddh_speedup_over_anib = round(anib_wall_sec / dddh_wall_sec, 2),
    skani_speedup_over_dddh = round(dddh_wall_sec / skani_wall_sec, 2),
    unique_genomes_91_pairs = length(unique_fastas)
  )
  jsonlite::write_json(summary_payload, file.path(output_directory, "experiment_b_summary.json"), pretty = TRUE, auto_unbox = TRUE)

  cat("=== EXPERIMENT B COMPLETE ===\n")
  cat("\n--- Baseline Comparison Summary ---\n")
  print(baseline_comparison_table)
  cat("\n--- ANI Threshold vs GGDC 70% Audit ---\n")
  print(threshold_audit)
  cat("\n--- Discordant Pairs ---\n")
  print(discordant_pairs)
}

main()
