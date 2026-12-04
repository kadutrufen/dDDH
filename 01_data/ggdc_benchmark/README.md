# GGDC 3.0 Benchmark Data Directory (`01_data/ggdc_benchmark/`)

Place your benchmark genomes and GGDC 3.0 reference outputs in this directory for Milestone 2 validation and GLM calibration verification.

## Expected Inputs

1. **Benchmark Genomes:** FASTA files (`.fna`, `.fa`, `.fasta`, or `.fna.gz`) placed under e.g. `01_data/ggdc_benchmark/genomes/`.
2. **GGDC Reference Table:** A TSV or CSV file matching the schema in [`benchmark_template.tsv`](file:///./benchmark_template.tsv):
   - `pair_label`: human-readable pair identifier
   - `query_fasta`: relative path (from workspace root or benchmark directory) or filename of genome A
   - `ref_fasta`: relative path or filename of genome B
   - `ggdc_d0`, `ggdc_dddh_f1`, `ggdc_ci_low_f1`, `ggdc_ci_high_f1`: GGDC Formula 1 ($d_0$) distance, dDDH%, and 95% CI bounds
   - `ggdc_d4`, `ggdc_dddh_f2`, `ggdc_ci_low_f2`, `ggdc_ci_high_f2`: GGDC Formula 2 ($d_4$) distance, dDDH%, and 95% CI bounds *(primary)*
   - `ggdc_d6`, `ggdc_dddh_f3`, `ggdc_ci_low_f3`, `ggdc_ci_high_f3`: GGDC Formula 3 ($d_6$) distance, dDDH%, and 95% CI bounds
   - `ggdc_delta_gc`: GGDC-reported $|\Delta\text{G+C}|$ (%)

> **Important:** `02_scripts/R/validate_benchmark.R` separates **Stage A (Distance Agreement on `d0/d4/d6/delta_gc`)** from **Stage B (Prediction Agreement on `dddh_f1/f2/f3` & CIs)**. Do not fabricate or fill missing columns with guesses—leave unobserved values as `NA`.
