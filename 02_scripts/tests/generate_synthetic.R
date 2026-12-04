#!/usr/bin/env Rscript
# generate_synthetic.R — Deterministic synthetic test genomes in 01_data/synthetic/
# for Milestone 1 verification (self-identity, formatting/contig-order invariance,
# exact symmetry, multi-copy repeat non-double-counting, and ~72% divergence + ΔGC).

suppressPackageStartupMessages({
  library(optparse)
})

option_list <- list(
  make_option("--out-dir", type = "character", default = NULL,
              help = "Output directory [default: <repo_root>/01_data/synthetic]"),
  make_option("--guardrail-out-dir", type = "character", default = NULL,
              help = "Optional directory to also write low-coverage island artifact test FASTA")
)
cli_options <- parse_args(OptionParser(option_list = option_list))

if (is.null(cli_options$`out-dir`)) {
  trailing_args <- commandArgs(trailingOnly = FALSE)
  file_flag <- sub("^--file=", "", trailing_args[grep("^--file=", trailing_args)])
  script_directory <- if (length(file_flag) > 0L) dirname(normalizePath(file_flag[1L])) else getwd()
  repository_root <- normalizePath(file.path(script_directory, "..", ".."))
  output_directory <- file.path(repository_root, "01_data", "synthetic")
} else {
  output_directory <- cli_options$`out-dir`
}

dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
set.seed(20261204L)

nucleotide_alphabet <- c("A", "C", "G", "T")

generate_random_sequence <- function(sequence_length, gc_fraction = 0.52) {
  at_probability <- (1.0 - gc_fraction) / 2.0
  gc_probability <- gc_fraction / 2.0
  sample(
    nucleotide_alphabet,
    size = sequence_length,
    replace = TRUE,
    prob = c(at_probability, gc_probability, gc_probability, at_probability)
  )
}

mutate_iid_positions <- function(sequence_vector, mutation_count, target_gc_bias = NULL) {
  mutated_sequence <- sequence_vector
  mutation_positions <- sample.int(length(mutated_sequence), size = mutation_count, replace = FALSE)
  for (position_index in mutation_positions) {
    original_base <- mutated_sequence[position_index]
    alternative_bases <- nucleotide_alphabet[nucleotide_alphabet != original_base]
    if (!is.null(target_gc_bias) && target_gc_bias == "high_gc") {
      gc_alternatives <- alternative_bases[alternative_bases %in% c("G", "C")]
      if (length(gc_alternatives) > 0L && runif(1L) < 0.85) {
        mutated_sequence[position_index] <- gc_alternatives[sample.int(length(gc_alternatives), 1L)]
      } else {
        mutated_sequence[position_index] <- alternative_bases[sample.int(length(alternative_bases), 1L)]
      }
    } else {
      mutated_sequence[position_index] <- alternative_bases[sample.int(length(alternative_bases), 1L)]
    }
  }
  mutated_sequence
}

write_wrapped_fasta <- function(output_path, contig_headers, contig_sequences, line_width = 80L) {
  file_connection <- file(output_path, open = "wt")
  on.exit(close(file_connection), add = TRUE)
  for (contig_index in seq_along(contig_headers)) {
    writeLines(paste0(">", contig_headers[contig_index]), file_connection)
    sequence_string <- paste(contig_sequences[[contig_index]], collapse = "")
    sequence_length <- nchar(sequence_string)
    line_starts <- seq(1L, sequence_length, by = line_width)
    line_ends <- pmin(line_starts + line_width - 1L, sequence_length)
    wrapped_lines <- substring(sequence_string, line_starts, line_ends)
    writeLines(wrapped_lines, file_connection)
  }
}

# 1. synthetic_reference_genome.fna: 24,000 bp (16 kb + 8 kb), TWO identical 2,500 bp copies of repeat_block
repeat_block <- generate_random_sequence(2500L, gc_fraction = 0.54)
reference_contig_one <- generate_random_sequence(16000L, gc_fraction = 0.52)
reference_contig_one[2001:4500] <- repeat_block
reference_contig_one[10001:12500] <- repeat_block
reference_contig_two <- generate_random_sequence(8000L, gc_fraction = 0.52)

write_wrapped_fasta(
  file.path(output_directory, "synthetic_reference_genome.fna"),
  c("synthetic_ref_contig1 chromosome_fragment_1", "synthetic_ref_contig2 plasmid_contig_2"),
  list(reference_contig_one, reference_contig_two),
  line_width = 80L
)

# 2. synthetic_reference_reordered.fna: identical sequences, reversed contig order, renamed headers, 60-bp wrap
write_wrapped_fasta(
  file.path(output_directory, "synthetic_reference_reordered.fna"),
  c("renamed_contig_two", "renamed_contig_one"),
  list(reference_contig_two, reference_contig_one),
  line_width = 60L
)

# 3. synthetic_95pct_extra_repeats.fna: ~95.0% identity (i.i.d. substitutions) + extra 3rd copy of repeat_block (26,500 bp)
repeats_contig_one <- mutate_iid_positions(reference_contig_one, mutation_count = 800L)
repeats_contig_two_core <- mutate_iid_positions(reference_contig_two, mutation_count = 400L)
extra_repeat_copy <- mutate_iid_positions(repeat_block, mutation_count = 125L)
repeats_contig_two <- c(repeats_contig_two_core, extra_repeat_copy)

write_wrapped_fasta(
  file.path(output_directory, "synthetic_95pct_extra_repeats.fna"),
  c("synthetic_repeats_contig1", "synthetic_repeats_contig2_with_extra_repeat"),
  list(repeats_contig_one, repeats_contig_two),
  line_width = 80L
)

# 4. synthetic_72pct_partial_gc_shift.fna: ~72% identity across 18 kb homologous core (GC-shifted) + 6 kb accessory
diverged_contig_one <- mutate_iid_positions(
  reference_contig_one[1:12000],
  mutation_count = 3360L,
  target_gc_bias = "high_gc"
)
diverged_contig_two <- mutate_iid_positions(
  reference_contig_two[1:6000],
  mutation_count = 1680L,
  target_gc_bias = "high_gc"
)
diverged_contig_accessory <- generate_random_sequence(6000L, gc_fraction = 0.72)

write_wrapped_fasta(
  file.path(output_directory, "synthetic_72pct_partial_gc_shift.fna"),
  c(
    "synthetic_diverged_contig1",
    "synthetic_diverged_contig2",
    "synthetic_diverged_contig3_accessory"
  ),
  list(diverged_contig_one, diverged_contig_two, diverged_contig_accessory),
  line_width = 80L
)

cat(sprintf(
  "[generate_synthetic.R] Wrote 4 deterministic synthetic FASTAs to %s\n",
  output_directory
))

if (!is.null(cli_options$`guardrail-out-dir`)) {
  guardrail_directory <- cli_options$`guardrail-out-dir`
  dir.create(guardrail_directory, recursive = TRUE, showWarnings = FALSE)
  island_backbone_contig <- generate_random_sequence(25000L, gc_fraction = 0.52)
  shared_mobile_segment <- reference_contig_two[1:900]
  write_wrapped_fasta(
    file.path(guardrail_directory, "synthetic_low_cov_shared_island.fna"),
    c("low_cov_unrelated_backbone", "low_cov_shared_900bp_island"),
    list(island_backbone_contig, shared_mobile_segment),
    line_width = 80L
  )
  cat(sprintf(
    "[generate_synthetic.R] Wrote low-coverage guardrail FASTA to %s\n",
    guardrail_directory
  ))
}
