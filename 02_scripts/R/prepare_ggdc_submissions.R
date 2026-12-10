#!/usr/bin/env Rscript
# prepare_ggdc_submissions.R — Minimum star-hub decomposition of a pairwise genome manifest
# into minimal GGDC 3.0 web submission bundles (1 query vs up to --max-refs-per-job references).

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})

option_list <- list(
  make_option("--manifest-in", type = "character", default = NULL,
              help = "Input pair manifest TSV (columns: fasta_a/query_fasta, fasta_b/ref_fasta, optional stratum)"),
  make_option("--out-dir", type = "character", default = "04_results/ggdc_upload_bundles",
              help = "Output directory for job bundles, ggdc_submission_plan.tsv, and UPLOAD_CHECKLIST.md [default: %default]"),
  make_option("--max-refs-per-job", type = "integer", default = 75L,
              help = "Maximum number of reference genomes per GGDC 3.0 job [default: %default]"),
  make_option("--copy-files", action = "store_true", default = FALSE,
              help = "Copy FASTAs instead of creating relative symlinks"),
  make_option("--stratum-filter", type = "character", default = NULL,
              help = "Optional comma-separated list of strata to include (e.g. S2_species_boundary)")
)

cli_options <- parse_args(OptionParser(option_list = option_list))
if (is.null(cli_options$`manifest-in`) || !file.exists(cli_options$`manifest-in`)) {
  stop("--manifest-in must point to an existing pair manifest TSV.")
}
if (!is.finite(cli_options$`max-refs-per-job`) || cli_options$`max-refs-per-job` < 1L) {
  stop("--max-refs-per-job must be >= 1.")
}

strip_fasta_extension <- function(input_paths) {
  base_names <- basename(as.character(input_paths))
  sub("\\.(fa|fna|fasta|fas)(\\.gz)?$", "", base_names, ignore.case = TRUE)
}

resolve_input_fasta_path <- function(raw_path, manifest_directory) {
  trimmed_path <- trimws(as.character(raw_path))
  if (file.exists(trimmed_path)) {
    return(trimmed_path)
  }
  candidate_relative <- file.path(manifest_directory, trimmed_path)
  if (file.exists(candidate_relative)) {
    return(candidate_relative)
  }
  stop(sprintf("Missing FASTA referenced in manifest: '%s'", trimmed_path))
}

compute_relative_path <- function(from_directory, target_file) {
  normalized_from <- normalizePath(from_directory, winslash = "/", mustWork = TRUE)
  normalized_target <- normalizePath(target_file, winslash = "/", mustWork = TRUE)
  from_parts <- strsplit(sub("^/+", "", normalized_from), "/", fixed = TRUE)[[1L]]
  target_parts <- strsplit(sub("^/+", "", normalized_target), "/", fixed = TRUE)[[1L]]

  from_parts <- from_parts[nzchar(from_parts)]
  target_parts <- target_parts[nzchar(target_parts)]

  max_shared <- min(length(from_parts), length(target_parts))
  common_prefix_count <- 0L
  while (common_prefix_count < max_shared &&
         from_parts[common_prefix_count + 1L] == target_parts[common_prefix_count + 1L]) {
    common_prefix_count <- common_prefix_count + 1L
  }

  up_steps <- rep("..", max(0L, length(from_parts) - common_prefix_count))
  down_steps <- if (common_prefix_count < length(target_parts)) {
    target_parts[(common_prefix_count + 1L):length(target_parts)]
  } else {
    character(0)
  }
  relative_segments <- c(up_steps, down_steps)
  if (length(relative_segments) == 0L) {
    return(".")
  }
  paste(relative_segments, collapse = "/")
}

build_degree_counts <- function(edges_matrix) {
  if (nrow(edges_matrix) == 0L) {
    return(integer(0))
  }
  vertex_endpoints <- c(edges_matrix[, 1L], edges_matrix[, 2L])
  degree_table <- table(vertex_endpoints)
  setNames(as.integer(degree_table), names(degree_table))
}

solve_greedy_vertex_cover <- function(edges_matrix, original_degrees) {
  remaining_edges <- edges_matrix
  selected_cover <- character(0)
  while (nrow(remaining_edges) > 0L) {
    degree_counts <- build_degree_counts(remaining_edges)
    vertex_names <- names(degree_counts)
    sort_order <- order(
      -as.integer(degree_counts),
      -as.integer(original_degrees[vertex_names]),
      vertex_names
    )
    chosen_vertex <- vertex_names[sort_order[1L]]
    selected_cover <- c(selected_cover, chosen_vertex)
    keep_mask <- remaining_edges[, 1L] != chosen_vertex & remaining_edges[, 2L] != chosen_vertex
    remaining_edges <- remaining_edges[keep_mask, , drop = FALSE]
  }
  sort(unique(selected_cover))
}

solve_component_vertex_cover <- function(edges_matrix, original_degrees) {
  if (nrow(edges_matrix) == 0L) {
    return(character(0))
  }
  greedy_seed_cover <- solve_greedy_vertex_cover(edges_matrix, original_degrees)
  component_vertices <- sort(unique(c(edges_matrix[, 1L], edges_matrix[, 2L])))
  if (length(component_vertices) > 50L) {
    return(greedy_seed_cover)
  }

  best_cover <- greedy_seed_cover
  best_degree_sum <- sum(as.integer(original_degrees[best_cover]))
  search_node_count <- 0L
  search_limit <- 25000L
  search_aborted <- FALSE

  is_better_cover <- function(candidate_cover) {
    if (length(candidate_cover) < length(best_cover)) {
      return(TRUE)
    }
    if (length(candidate_cover) > length(best_cover)) {
      return(FALSE)
    }
    candidate_degree_sum <- sum(as.integer(original_degrees[candidate_cover]))
    if (candidate_degree_sum != best_degree_sum) {
      return(candidate_degree_sum > best_degree_sum)
    }
    paste(sort(candidate_cover), collapse = "|") < paste(sort(best_cover), collapse = "|")
  }

  search_branch_and_bound <- function(current_edges, current_chosen) {
    if (search_aborted) {
      return(invisible(NULL))
    }
    search_node_count <<- search_node_count + 1L
    if (search_node_count > search_limit) {
      search_aborted <<- TRUE
      return(invisible(NULL))
    }

    reduced_edges <- current_edges
    reduced_chosen <- current_chosen

    repeat {
      if (nrow(reduced_edges) == 0L) {
        if (is_better_cover(reduced_chosen)) {
          best_cover <<- sort(unique(reduced_chosen))
          best_degree_sum <<- sum(as.integer(original_degrees[best_cover]))
        }
        return(invisible(NULL))
      }
      if (length(reduced_chosen) > length(best_cover)) {
        return(invisible(NULL))
      }
      degree_counts <- build_degree_counts(reduced_edges)
      leaf_vertices <- sort(names(degree_counts)[degree_counts == 1L])
      if (length(leaf_vertices) == 0L) {
        break
      }
      first_leaf <- leaf_vertices[1L]
      incident_index <- which(reduced_edges[, 1L] == first_leaf | reduced_edges[, 2L] == first_leaf)[1L]
      leaf_neighbor <- if (reduced_edges[incident_index, 1L] == first_leaf) {
        reduced_edges[incident_index, 2L]
      } else {
        reduced_edges[incident_index, 1L]
      }
      reduced_chosen <- c(reduced_chosen, leaf_neighbor)
      if (length(reduced_chosen) > length(best_cover)) {
        return(invisible(NULL))
      }
      keep_mask <- reduced_edges[, 1L] != leaf_neighbor & reduced_edges[, 2L] != leaf_neighbor
      reduced_edges <- reduced_edges[keep_mask, , drop = FALSE]
    }

    degree_counts <- build_degree_counts(reduced_edges)
    vertex_names <- names(degree_counts)
    pivot_order <- order(
      -as.integer(degree_counts),
      -as.integer(original_degrees[vertex_names]),
      vertex_names
    )
    pivot_vertex <- vertex_names[pivot_order[1L]]

    keep_without_pivot <- reduced_edges[, 1L] != pivot_vertex & reduced_edges[, 2L] != pivot_vertex
    search_branch_and_bound(reduced_edges[keep_without_pivot, , drop = FALSE], c(reduced_chosen, pivot_vertex))

    incident_mask <- reduced_edges[, 1L] == pivot_vertex | reduced_edges[, 2L] == pivot_vertex
    pivot_neighbors <- unique(ifelse(
      reduced_edges[incident_mask, 1L] == pivot_vertex,
      reduced_edges[incident_mask, 2L],
      reduced_edges[incident_mask, 1L]
    ))
    if (length(reduced_chosen) + length(pivot_neighbors) <= length(best_cover)) {
      keep_without_neighbors <- !(reduced_edges[, 1L] %in% pivot_neighbors |
                                    reduced_edges[, 2L] %in% pivot_neighbors)
      search_branch_and_bound(
        reduced_edges[keep_without_neighbors, , drop = FALSE],
        c(reduced_chosen, pivot_neighbors)
      )
    }
  }

  search_branch_and_bound(edges_matrix, character(0))
  sort(unique(best_cover))
}

decompose_connected_components <- function(edges_table) {
  all_vertices <- sort(unique(c(edges_table$stem_first, edges_table$stem_second)))
  adjacency_list <- setNames(vector("list", length(all_vertices)), all_vertices)
  for (row_index in seq_len(nrow(edges_table))) {
    vertex_one <- edges_table$stem_first[row_index]
    vertex_two <- edges_table$stem_second[row_index]
    adjacency_list[[vertex_one]] <- c(adjacency_list[[vertex_one]], vertex_two)
    adjacency_list[[vertex_two]] <- c(adjacency_list[[vertex_two]], vertex_one)
  }

  visited_lookup <- setNames(rep(FALSE, length(all_vertices)), all_vertices)
  component_groups <- list()
  for (start_vertex in all_vertices) {
    if (visited_lookup[[start_vertex]]) {
      next
    }
    queue_vertices <- start_vertex
    visited_lookup[[start_vertex]] <- TRUE
    component_members <- character(0)
    while (length(queue_vertices) > 0L) {
      current_vertex <- queue_vertices[1L]
      queue_vertices <- queue_vertices[-1L]
      component_members <- c(component_members, current_vertex)
      for (neighbor_vertex in adjacency_list[[current_vertex]]) {
        if (!visited_lookup[[neighbor_vertex]]) {
          visited_lookup[[neighbor_vertex]] <- TRUE
          queue_vertices <- c(queue_vertices, neighbor_vertex)
        }
      }
    }
    component_edges <- edges_table[
      stem_first %in% component_members & stem_second %in% component_members
    ]
    component_groups[[length(component_groups) + 1L]] <- component_edges
  }
  component_groups
}

plan_star_hubs <- function(edges_table, size_bytes_lookup, max_refs_per_job) {
  if (nrow(edges_table) == 0L) {
    return(list())
  }
  full_edges_matrix <- as.matrix(edges_table[, .(stem_first, stem_second)])
  original_degrees <- build_degree_counts(full_edges_matrix)

  component_list <- decompose_connected_components(edges_table)
  cover_vertices <- character(0)
  for (component_edges in component_list) {
    component_matrix <- as.matrix(component_edges[, .(stem_first, stem_second)])
    component_cover <- solve_component_vertex_cover(component_matrix, original_degrees)
    cover_vertices <- c(cover_vertices, component_cover)
  }
  cover_vertices <- sort(unique(cover_vertices))

  hub_edges_map <- setNames(vector("list", length(cover_vertices)), cover_vertices)
  for (row_index in seq_len(nrow(edges_table))) {
    edge_row <- edges_table[row_index]
    first_in_cover <- edge_row$stem_first %in% cover_vertices
    second_in_cover <- edge_row$stem_second %in% cover_vertices
    chosen_hub <- if (first_in_cover && !second_in_cover) {
      edge_row$stem_first
    } else if (!first_in_cover && second_in_cover) {
      edge_row$stem_second
    } else {
      degree_first <- original_degrees[[edge_row$stem_first]]
      degree_second <- original_degrees[[edge_row$stem_second]]
      if (degree_first != degree_second) {
        if (degree_first > degree_second) edge_row$stem_first else edge_row$stem_second
      } else {
        size_first <- size_bytes_lookup[[edge_row$stem_first]]
        size_second <- size_bytes_lookup[[edge_row$stem_second]]
        if (size_first != size_second) {
          if (size_first < size_second) edge_row$stem_first else edge_row$stem_second
        } else {
          edge_row$stem_first
        }
      }
    }
    partner_stem <- if (chosen_hub == edge_row$stem_first) edge_row$stem_second else edge_row$stem_first
    hub_edges_map[[chosen_hub]][[length(hub_edges_map[[chosen_hub]]) + 1L]] <- list(
      reference_stem = partner_stem,
      stratum = edge_row$stratum
    )
  }

  active_hub_stems <- names(hub_edges_map)[vapply(hub_edges_map, length, integer(1)) > 0L]
  hub_ref_counts <- vapply(active_hub_stems, function(hub_stem) length(hub_edges_map[[hub_stem]]), integer(1))
  hub_sort_order <- order(-hub_ref_counts, active_hub_stems)
  ordered_hub_stems <- active_hub_stems[hub_sort_order]

  job_entries <- list()
  for (hub_stem in ordered_hub_stems) {
    assigned_records <- hub_edges_map[[hub_stem]]
    assigned_ref_stems <- vapply(assigned_records, function(item) item$reference_stem, character(1))
    assigned_strata <- vapply(assigned_records, function(item) item$stratum, character(1))
    ref_order <- order(assigned_ref_stems)
    assigned_ref_stems <- assigned_ref_stems[ref_order]
    assigned_strata <- assigned_strata[ref_order]

    total_refs <- length(assigned_ref_stems)
    chunk_starts <- seq(1L, total_refs, by = max_refs_per_job)
    for (chunk_start in chunk_starts) {
      chunk_end <- min(chunk_start + max_refs_per_job - 1L, total_refs)
      chunk_refs <- assigned_ref_stems[chunk_start:chunk_end]
      chunk_strata <- assigned_strata[chunk_start:chunk_end]
      job_entries[[length(job_entries) + 1L]] <- list(
        query_stem = hub_stem,
        reference_stems = chunk_refs,
        pair_strata = chunk_strata
      )
    }
  }
  job_entries
}

manifest_path <- cli_options$`manifest-in`
manifest_directory <- dirname(manifest_path)
manifest_table <- fread(manifest_path)

query_column <- if ("fasta_a" %in% names(manifest_table)) {
  "fasta_a"
} else if ("query_fasta" %in% names(manifest_table)) {
  "query_fasta"
} else {
  stop("Manifest must contain 'fasta_a' or 'query_fasta'.")
}
ref_column <- if ("fasta_b" %in% names(manifest_table)) {
  "fasta_b"
} else if ("ref_fasta" %in% names(manifest_table)) {
  "ref_fasta"
} else {
  stop("Manifest must contain 'fasta_b' or 'ref_fasta'.")
}

if (!is.null(cli_options$`stratum-filter`) && nzchar(trimws(cli_options$`stratum-filter`))) {
  if (!"stratum" %in% names(manifest_table)) {
    stop("--stratum-filter requested, but manifest has no 'stratum' column.")
  }
  allowed_strata <- trimws(unlist(strsplit(cli_options$`stratum-filter`, ",")))
  manifest_table <- manifest_table[stratum %in% allowed_strata]
}

if (nrow(manifest_table) == 0L) {
  stop("Manifest contains 0 pairs after filtering.")
}

manifest_table[, `:=`(
  resolved_a = vapply(get(query_column), resolve_input_fasta_path, character(1), manifest_directory = manifest_directory),
  resolved_b = vapply(get(ref_column), resolve_input_fasta_path, character(1), manifest_directory = manifest_directory),
  stratum_value = if ("stratum" %in% names(manifest_table)) as.character(stratum) else "UNSPECIFIED"
)]
manifest_table[, `:=`(
  stem_a = strip_fasta_extension(resolved_a),
  stem_b = strip_fasta_extension(resolved_b)
)]

all_resolved_paths <- c(manifest_table$resolved_a, manifest_table$resolved_b)
all_stems <- c(manifest_table$stem_a, manifest_table$stem_b)
stem_to_path_table <- unique(data.table(genome_stem = all_stems, fasta_path = all_resolved_paths))
duplicate_stems <- stem_to_path_table[, .N, by = genome_stem][N > 1L]
if (nrow(duplicate_stems) > 0L) {
  stop(sprintf(
    "Multiple distinct FASTA paths share genome stem '%s'.",
    duplicate_stems$genome_stem[1L]
  ))
}

path_lookup <- setNames(stem_to_path_table$fasta_path, stem_to_path_table$genome_stem)
size_bytes_lookup <- setNames(
  as.numeric(file.info(stem_to_path_table$fasta_path)$size),
  stem_to_path_table$genome_stem
)

undirected_edges <- manifest_table[stem_a != stem_b, .(
  stem_first = pmin(stem_a, stem_b),
  stem_second = pmax(stem_a, stem_b),
  stratum = stratum_value
)]
undirected_edges <- unique(undirected_edges, by = c("stem_first", "stem_second"))
if (nrow(undirected_edges) == 0L) {
  stop("Manifest has 0 non-self unordered pairs.")
}

planned_jobs <- plan_star_hubs(undirected_edges, size_bytes_lookup, cli_options$`max-refs-per-job`)
if (length(planned_jobs) > 1L) {
  job_s2_counts <- vapply(planned_jobs, function(job_spec) {
    sum(grepl("^S2", job_spec$pair_strata))
  }, integer(1))
  job_has_s2 <- as.integer(job_s2_counts > 0L)
  job_ref_counts <- vapply(planned_jobs, function(job_spec) {
    length(job_spec$reference_stems)
  }, integer(1))
  job_upload_bytes <- vapply(planned_jobs, function(job_spec) {
    size_bytes_lookup[[job_spec$query_stem]] + sum(vapply(
      job_spec$reference_stems,
      function(ref_stem) size_bytes_lookup[[ref_stem]],
      numeric(1)
    ))
  }, numeric(1))
  job_query_stems <- vapply(planned_jobs, function(job_spec) job_spec$query_stem, character(1))
  roi_order <- order(-job_has_s2, -job_s2_counts, -job_ref_counts, job_upload_bytes, job_query_stems)
  planned_jobs <- planned_jobs[roi_order]
}

s2_edges <- undirected_edges[grepl("^S2", stratum)]
s2_job_count <- if (nrow(s2_edges) > 0L) {
  length(plan_star_hubs(s2_edges, size_bytes_lookup, cli_options$`max-refs-per-job`))
} else {
  0L
}

total_unique_pairs <- nrow(undirected_edges)
job_pair_counts <- vapply(planned_jobs, function(job_spec) length(job_spec$reference_stems), integer(1))
job_s2_covered_counts <- vapply(planned_jobs, function(job_spec) sum(grepl("^S2", job_spec$pair_strata)), integer(1))
cumulative_pair_totals <- cumsum(job_pair_counts)
cumulative_pct_values <- round(100.0 * cumulative_pair_totals / total_unique_pairs, 2)

output_dir <- cli_options$`out-dir`
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
existing_job_dirs <- list.dirs(output_dir, full.names = TRUE, recursive = FALSE)
existing_job_dirs <- existing_job_dirs[grepl("^job_[0-9]+", basename(existing_job_dirs))]
if (length(existing_job_dirs) > 0L) {
  unlink(existing_job_dirs, recursive = TRUE, force = TRUE)
}

roi_milestone_lines <- character(0)
if (any(job_s2_covered_counts > 0L)) {
  last_s2_job_index <- max(which(job_s2_covered_counts > 0L))
  roi_milestone_lines <- c(
    roi_milestone_lines,
    sprintf(
      "  - **S2 Species Boundary Complete (Job %d):** %d/%d S2 pairs + %d/%d total pairs (%.2f%%)",
      last_s2_job_index,
      sum(job_s2_covered_counts),
      nrow(s2_edges),
      cumulative_pair_totals[last_s2_job_index],
      total_unique_pairs,
      cumulative_pct_values[last_s2_job_index]
    )
  )
}
for (milestone_k in c(5L, 8L, 10L, 15L)) {
  if (length(planned_jobs) >= milestone_k) {
    roi_milestone_lines <- c(
      roi_milestone_lines,
      sprintf(
        "  - **Top %d Jobs:** %d/%d pairs (%.2f%%) incl. %d/%d S2 pairs",
        milestone_k,
        cumulative_pair_totals[milestone_k],
        total_unique_pairs,
        cumulative_pct_values[milestone_k],
        sum(job_s2_covered_counts[seq_len(milestone_k)]),
        nrow(s2_edges)
      )
    )
  }
}

plan_rows <- vector("list", length(planned_jobs))
checklist_lines <- c(
  "# GGDC 3.0 Star-Hub Submission Checklist (ROI-Prioritized)",
  "",
  sprintf("- Source manifest: `%s`", manifest_path),
  sprintf("- Total unique non-self pairs covered: **%d** across **%d** unique genomes", total_unique_pairs, length(path_lookup)),
  sprintf("- Minimal GGDC 3.0 web jobs required (max %d references/job): **%d**", cli_options$`max-refs-per-job`, length(planned_jobs)),
  if (s2_job_count > 0L) {
    sprintf("- Minimal GGDC 3.0 web jobs for `S2_species_boundary` alone (%d pairs): **%d**", nrow(s2_edges), s2_job_count)
  } else {
    NULL
  },
  "- Priority ordering: `S2` species-boundary hubs first, then largest multi-reference star hubs (`n_references` DESC), then smallest upload footprint (`total_upload_mb` ASC).",
  "- **GGDC 3.0 Upload Tip (1 Query vs Multiple References):** For each `job_*` folder, upload the single file in `query/` as **Query Genome**, then multi-select **all** files inside `references/` (`Ctrl+A`, up to 75 per submission) as **Reference Genomes** so GGDC evaluates the entire star hub in one run.",
  if (length(roi_milestone_lines) > 0L) c("- Cumulative ROI milestones:", roi_milestone_lines) else NULL,
  "",
  "## Submission Jobs",
  ""
)

for (job_index in seq_along(planned_jobs)) {
  job_spec <- planned_jobs[[job_index]]
  query_stem <- job_spec$query_stem
  reference_stems <- job_spec$reference_stems
  sanitized_stem <- gsub("[^A-Za-z0-9._-]+", "_", query_stem)
  job_identifier <- sprintf("job_%02d_%s", job_index, substr(sanitized_stem, 1L, 36L))

  job_directory <- file.path(output_dir, job_identifier)
  query_subdir <- file.path(job_directory, "query")
  refs_subdir <- file.path(job_directory, "references")
  dir.create(query_subdir, recursive = TRUE, showWarnings = FALSE)
  dir.create(refs_subdir, recursive = TRUE, showWarnings = FALSE)

  query_source_path <- path_lookup[[query_stem]]
  query_dest_path <- file.path(query_subdir, basename(query_source_path))
  if (isTRUE(cli_options$`copy-files`)) {
    copy_ok <- file.copy(query_source_path, query_dest_path, overwrite = TRUE)
    if (!isTRUE(copy_ok)) stop(sprintf("Failed copying %s", query_source_path))
  } else {
    relative_query_link <- compute_relative_path(query_subdir, query_source_path)
    link_ok <- file.symlink(relative_query_link, query_dest_path)
    if (!isTRUE(link_ok) || !file.exists(query_dest_path)) {
      stop(sprintf("Failed creating valid symlink %s -> %s", query_dest_path, relative_query_link))
    }
  }

  reference_display_paths <- character(length(reference_stems))
  covered_pair_labels <- character(length(reference_stems))
  total_bytes <- size_bytes_lookup[[query_stem]]

  for (ref_index in seq_along(reference_stems)) {
    ref_stem <- reference_stems[[ref_index]]
    ref_source_path <- path_lookup[[ref_stem]]
    ref_dest_path <- file.path(refs_subdir, basename(ref_source_path))
    if (isTRUE(cli_options$`copy-files`)) {
      copy_ok <- file.copy(ref_source_path, ref_dest_path, overwrite = TRUE)
      if (!isTRUE(copy_ok)) stop(sprintf("Failed copying %s", ref_source_path))
    } else {
      relative_ref_link <- compute_relative_path(refs_subdir, ref_source_path)
      link_ok <- file.symlink(relative_ref_link, ref_dest_path)
      if (!isTRUE(link_ok) || !file.exists(ref_dest_path)) {
        stop(sprintf("Failed creating valid symlink %s -> %s", ref_dest_path, relative_ref_link))
      }
    }
    reference_display_paths[ref_index] <- ref_source_path
    covered_pair_labels[ref_index] <- paste0(query_stem, "__vs__", ref_stem)
    total_bytes <- total_bytes + size_bytes_lookup[[ref_stem]]
  }

  total_upload_mb <- round(total_bytes / 1e6, 3)
  unique_strata <- paste(sort(unique(job_spec$pair_strata)), collapse = ";")
  s2_covered <- job_s2_covered_counts[job_index]
  cum_pairs <- cumulative_pair_totals[job_index]
  cum_pct <- cumulative_pct_values[job_index]

  plan_rows[[job_index]] <- data.table(
    job_id = job_identifier,
    query_fasta = query_source_path,
    n_references = length(reference_stems),
    s2_pairs_covered = s2_covered,
    cumulative_pairs_covered = cum_pairs,
    cumulative_pct_covered = cum_pct,
    reference_fastas = paste(reference_display_paths, collapse = ";"),
    covered_pairs = paste(covered_pair_labels, collapse = ";"),
    covered_strata = unique_strata,
    total_upload_mb = total_upload_mb
  )

  checklist_lines <- c(
    checklist_lines,
    sprintf(
      "- [ ] **%s**: 1 query (`%s`) vs **%d** reference(s) (%.2f MB | S2: %d | cum: %d/%d [%.2f%%]) [%s]",
      job_identifier,
      basename(query_source_path),
      length(reference_stems),
      total_upload_mb,
      s2_covered,
      cum_pairs,
      total_unique_pairs,
      cum_pct,
      unique_strata
    )
  )
}

submission_plan_table <- rbindlist(plan_rows, use.names = TRUE)
plan_tsv_path <- file.path(output_dir, "ggdc_submission_plan.tsv")
checklist_md_path <- file.path(output_dir, "UPLOAD_CHECKLIST.md")
fwrite(submission_plan_table, plan_tsv_path, sep = "\t", quote = FALSE)
writeLines(checklist_lines, checklist_md_path)

cat(sprintf(
  "[prepare_ggdc_submissions.R] Planned %d GGDC 3.0 job(s) covering %d unique pairs (%d genomes) -> %s\n",
  nrow(submission_plan_table),
  nrow(undirected_edges),
  length(path_lookup),
  plan_tsv_path
))
if (s2_job_count > 0L) {
  cat(sprintf(
    "[prepare_ggdc_submissions.R] S2_species_boundary subset alone (%d pairs) requires %d GGDC 3.0 job(s).\n",
    nrow(s2_edges),
    s2_job_count
  ))
}
