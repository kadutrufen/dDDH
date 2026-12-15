#!/usr/bin/env Rscript
# render_manuscripts.R — Verify bibliography DOIs and render both reproducible
# R Markdown manuscripts (Bioinformatics Application Note & Microbial Genomics
# Methods/Resource Article) to PDF, DOCX, and HTML under 04_results/manuscripts/.

suppressPackageStartupMessages({
  library(rmarkdown)
})

resolve_repository_root <- function() {
  script_args <- commandArgs(trailingOnly = FALSE)
  file_flag <- grep("^--file=", script_args, value = TRUE)
  if (length(file_flag) == 1L) {
    script_path <- normalizePath(sub("^--file=", "", file_flag), mustWork = TRUE)
    candidate_root <- normalizePath(file.path(dirname(script_path), "../.."), mustWork = TRUE)
    if (file.exists(file.path(candidate_root, "CITATION.cff"))) {
      return(candidate_root)
    }
  }
  current_dir <- normalizePath(".", mustWork = TRUE)
  if (file.exists(file.path(current_dir, "CITATION.cff"))) {
    return(current_dir)
  }
  stop("Unable to resolve dDDH repository root from: ", current_dir)
}

verify_bibliography_dois <- function(bib_file_path) {
  expected_dois <- c(
    wayne1987 = "10.1099/00207713-37-4-463",
    henz2005 = "10.1093/bioinformatics/bth324",
    camacho2009 = "10.1186/1471-2105-10-421",
    richter2009 = "10.1073/pnas.0906412106",
    auch2010a = "10.4056/sigs.531120",
    auch2010b = "10.4056/sigs.541628",
    meierkolthoff2013 = "10.1186/1471-2105-14-60",
    meierkolthoff2014 = "10.1099/ijs.0.056994-0",
    lefort2015 = "10.1093/molbev/msv150",
    ditommaso2017 = "10.1038/nbt.3820",
    chun2018 = "10.1099/ijsem.0.002516",
    marcais2018 = "10.1371/journal.pcbi.1005944",
    jain2018 = "10.1038/s41467-018-07641-9",
    gruning2018 = "10.1038/s41592-018-0046-7",
    paradis2019 = "10.1093/bioinformatics/bty633",
    meierkolthoff2019 = "10.1038/s41467-019-10210-3",
    meierkolthoff2022 = "10.1093/nar/gkab902",
    shaw2023 = "10.1038/s41592-023-02018-3",
    riesco2024 = "10.1099/ijsem.0.006300",
    freese2026 = "10.1093/nar/gkaf1110"
  )

  if (!file.exists(bib_file_path)) {
    stop("Missing bibliography file: ", bib_file_path)
  }
  bib_lines <- readLines(bib_file_path, warn = FALSE)
  observed_dois <- character(0)
  current_key <- NA_character_
  for (line_text in bib_lines) {
    entry_match <- regmatches(line_text, regexec("^\\s*@article\\{([^,]+),", line_text))[[1L]]
    if (length(entry_match) == 2L) {
      current_key <- trimws(entry_match[2L])
      next
    }
    doi_match <- regmatches(line_text, regexec("^\\s*doi\\s*=\\s*\\{([^}]+)\\}", line_text))[[1L]]
    if (length(doi_match) == 2L && !is.na(current_key)) {
      observed_dois[current_key] <- trimws(doi_match[2L])
    }
  }

  missing_keys <- setdiff(names(expected_dois), names(observed_dois))
  extra_keys <- setdiff(names(observed_dois), names(expected_dois))
  if (length(missing_keys) > 0L || length(extra_keys) > 0L) {
    stop(
      "Bibliography key mismatch. Missing: [", paste(missing_keys, collapse = ", "),
      "] Extra: [", paste(extra_keys, collapse = ", "), "]"
    )
  }
  for (entry_key in names(expected_dois)) {
    if (!identical(unname(observed_dois[entry_key]), unname(expected_dois[entry_key]))) {
      stop(
        "DOI mismatch for ", entry_key, ": expected ", expected_dois[entry_key],
        ", observed ", observed_dois[entry_key]
      )
    }
  }
  cat(sprintf("[render_manuscripts.R] Verified %d/%d DOIs in %s\n",
              length(observed_dois), length(expected_dois), basename(bib_file_path)))
  length(observed_dois)
}

extract_pdf_page_count <- function(pdf_file_path) {
  pdfinfo_bin <- Sys.which("pdfinfo")
  if (!nzchar(pdfinfo_bin)) {
    return(NA_integer_)
  }
  info_lines <- system2(pdfinfo_bin, args = c(pdf_file_path), stdout = TRUE, stderr = FALSE)
  pages_line <- grep("^Pages:", info_lines, value = TRUE)
  if (length(pages_line) == 0L) {
    return(NA_integer_)
  }
  as.integer(trimws(sub("^Pages:", "", pages_line[1L])))
}

count_plain_words <- function(text_lines) {
  collapsed_text <- paste(text_lines, collapse = " ")
  cleaned_text <- gsub("[^[:alnum:]'-]+", " ", collapsed_text)
  token_vector <- unlist(strsplit(trimws(cleaned_text), "\\s+"))
  sum(nzchar(token_vector))
}

extract_docx_plain_lines <- function(docx_file_path) {
  pandoc_bin <- Sys.which("pandoc")
  if (!nzchar(pandoc_bin)) {
    stop("pandoc executable not found on PATH for word-count inspection.")
  }
  system2(pandoc_bin, args = c(docx_file_path, "-t", "plain", "--wrap=none"), stdout = TRUE, stderr = FALSE)
}

compute_manuscript_word_metrics <- function(docx_file_path) {
  plain_lines <- extract_docx_plain_lines(docx_file_path)
  ref_heading_indices <- grep("^([0-9]+\\s+)?References\\s*$", plain_lines)
  body_lines <- if (length(ref_heading_indices) >= 1L) {
    plain_lines[seq_len(ref_heading_indices[length(ref_heading_indices)] - 1L)]
  } else {
    plain_lines
  }

  impact_words <- NA_integer_
  impact_start <- grep("^([0-9]+\\s+)?Impact Statement\\s*$", body_lines)
  data_summary_start <- grep("^([0-9]+\\s+)?Data Summary\\s*$", body_lines)
  if (length(impact_start) >= 1L && length(data_summary_start) >= 1L && data_summary_start[1L] > impact_start[1L]) {
    impact_slice <- body_lines[(impact_start[1L] + 1L):(data_summary_start[1L] - 1L)]
    impact_words <- count_plain_words(impact_slice)
  }

  prose_lines <- body_lines[
    !grepl("^\\s*[-=+_ ]+$", body_lines) & !grepl("  ", trimws(body_lines), fixed = TRUE)
  ]

  list(
    total_words = count_plain_words(plain_lines),
    body_excl_refs_words = count_plain_words(body_lines),
    prose_excl_tables_words = count_plain_words(prose_lines),
    impact_statement_words = impact_words
  )
}

render_manuscript_formats <- function(rmd_path, output_dir, output_stem, intermediates_root) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  format_specs <- list(
    list(format_name = "pdf_document", extension = "pdf"),
    list(format_name = "word_document", extension = "docx"),
    list(format_name = "html_document", extension = "html")
  )
  rendered_paths <- character(0)

  for (format_entry in format_specs) {
    format_name <- format_entry$format_name
    output_filename <- paste0(output_stem, ".", format_entry$extension)
    output_full_path <- file.path(output_dir, output_filename)
    stage_intermediates <- file.path(intermediates_root, paste0(output_stem, "_", format_entry$extension))
    dir.create(stage_intermediates, recursive = TRUE, showWarnings = FALSE)

    cat(sprintf("[render_manuscripts.R] Rendering %s -> %s ...\n", basename(rmd_path), output_full_path))
    rmarkdown::render(
      input = rmd_path,
      output_format = format_name,
      output_file = output_filename,
      output_dir = output_dir,
      intermediates_dir = stage_intermediates,
      knit_root_dir = dirname(rmd_path),
      envir = new.env(parent = globalenv()),
      quiet = TRUE
    )
    unlink(stage_intermediates, recursive = TRUE, force = TRUE)

    if (!file.exists(output_full_path) || file.info(output_full_path)$size <= 0) {
      stop("Failed to generate non-empty manuscript output: ", output_full_path)
    }
    rendered_paths[format_entry$extension] <- output_full_path
  }
  rendered_paths
}

render_supplementary_formats <- function(rmd_path, output_dir, output_stem, intermediates_root) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  format_specs <- list(
    list(format_name = "pdf_document", extension = "pdf"),
    list(format_name = "word_document", extension = "docx")
  )
  rendered_paths <- character(0)

  for (format_entry in format_specs) {
    format_name <- format_entry$format_name
    output_filename <- paste0(output_stem, ".", format_entry$extension)
    output_full_path <- file.path(output_dir, output_filename)
    stage_intermediates <- file.path(intermediates_root, paste0(output_stem, "_", format_entry$extension))
    dir.create(stage_intermediates, recursive = TRUE, showWarnings = FALSE)

    cat(sprintf("[render_manuscripts.R] Rendering %s -> %s ...\n", basename(rmd_path), output_full_path))
    rmarkdown::render(
      input = rmd_path,
      output_format = format_name,
      output_file = output_filename,
      output_dir = output_dir,
      intermediates_dir = stage_intermediates,
      knit_root_dir = dirname(rmd_path),
      envir = new.env(parent = globalenv()),
      quiet = TRUE
    )
    unlink(stage_intermediates, recursive = TRUE, force = TRUE)

    if (!file.exists(output_full_path) || file.info(output_full_path)$size <= 0) {
      stop("Failed to generate non-empty supplementary output: ", output_full_path)
    }
    rendered_paths[format_entry$extension] <- output_full_path
  }
  rendered_paths
}

repo_root <- resolve_repository_root()
manuscripts_source_dir <- file.path(repo_root, "03_docs/manuscripts")
manuscripts_output_dir <- file.path(repo_root, "04_results/manuscripts")
intermediates_root <- file.path(manuscripts_output_dir, ".intermediates")

verified_doi_count <- verify_bibliography_dois(file.path(manuscripts_source_dir, "references.bib"))

manuscript_targets <- list(
  list(
    label = "Bioinformatics Application Note",
    rmd_path = file.path(manuscripts_source_dir, "bioinformatics_app_note/dddh_bioinformatics_app_note.Rmd"),
    output_dir = file.path(manuscripts_output_dir, "bioinformatics_app_note"),
    output_stem = "bioinformatics_app_note"
  ),
  list(
    label = "Microbial Genomics Article",
    rmd_path = file.path(manuscripts_source_dir, "microbial_genomics/dddh_microbial_genomics.Rmd"),
    output_dir = file.path(manuscripts_output_dir, "microbial_genomics"),
    output_stem = "microbial_genomics"
  )
)

cat("\n=== RENDERING REPRODUCIBLE MANUSCRIPTS ===\n")
for (target_entry in manuscript_targets) {
  rendered_files <- render_manuscript_formats(
    rmd_path = target_entry$rmd_path,
    output_dir = target_entry$output_dir,
    output_stem = target_entry$output_stem,
    intermediates_root = intermediates_root
  )
  page_count <- extract_pdf_page_count(rendered_files["pdf"])
  word_metrics <- compute_manuscript_word_metrics(rendered_files["docx"])
  pdf_kb <- file.info(rendered_files["pdf"])$size / 1024
  docx_kb <- file.info(rendered_files["docx"])$size / 1024
  html_kb <- file.info(rendered_files["html"])$size / 1024

  cat(sprintf(
    "\n[%s]\n  PDF : %s (%.1f KB, %d pages)\n  DOCX: %s (%.1f KB)\n  HTML: %s (%.1f KB)\n  Words: %d prose (excl. tables/refs) | %d body (incl. tables, excl. refs) | %d total (incl. refs)\n",
    target_entry$label,
    rendered_files["pdf"], pdf_kb, page_count,
    rendered_files["docx"], docx_kb,
    rendered_files["html"], html_kb,
    word_metrics$prose_excl_tables_words,
    word_metrics$body_excl_refs_words,
    word_metrics$total_words
  ))
  if (!is.na(word_metrics$impact_statement_words)) {
    cat(sprintf("  Impact Statement words : %d (limit <= 150)\n", word_metrics$impact_statement_words))
    if (word_metrics$impact_statement_words > 150L) {
      stop("Impact Statement exceeds 150-word limit: ", word_metrics$impact_statement_words)
    }
  }
}

supp_rmd_path <- file.path(manuscripts_source_dir, "microbial_genomics/supplementary_information.Rmd")
if (file.exists(supp_rmd_path)) {
  cat("\n=== RENDERING SUPPLEMENTARY INFORMATION ===\n")
  supp_files <- render_supplementary_formats(
    rmd_path = supp_rmd_path,
    output_dir = file.path(manuscripts_output_dir, "microbial_genomics"),
    output_stem = "supplementary_information",
    intermediates_root = intermediates_root
  )
  supp_pages <- extract_pdf_page_count(supp_files["pdf"])
  cat(sprintf(
    "\n[Microbial Genomics Supplementary Information]\n  PDF : %s (%.1f KB, %d pages)\n  DOCX: %s (%.1f KB)\n",
    supp_files["pdf"], file.info(supp_files["pdf"])$size / 1024, supp_pages,
    supp_files["docx"], file.info(supp_files["docx"])$size / 1024
  ))
}

unlink(intermediates_root, recursive = TRUE, force = TRUE)
cat(sprintf("\n[render_manuscripts.R] SUCCESS: All manuscript and supplementary files rendered cleanly (%d verified DOIs).\n", verified_doi_count))
