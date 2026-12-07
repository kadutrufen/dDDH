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

## Milestone 2 End-to-End GGDC 3.0 Workflow

1. **Bundle minimal star-hub web submissions** (1 query vs. up to 75 references per GGDC 3.0 job):
   ```bash
   mamba run -n dddh Rscript 02_scripts/R/prepare_ggdc_submissions.R \
     --manifest-in 01_data/ggdc_benchmark/milestone2_benchmark_manifest.tsv \
     --out-dir 04_results/ggdc_upload_bundles
   ```
   Upload each `job_*/query/` + `job_*/references/` directory following `04_results/ggdc_upload_bundles/UPLOAD_CHECKLIST.md`.
2. **Ingest emailed GGDC 3.0 CSV tables** (merging onto manifest + local baseline):
   ```bash
   mamba run -n dddh Rscript 02_scripts/R/ingest_ggdc_results.R \
     --ggdc-csv-dir 01_data/ggdc_benchmark/ggdc_raw_csvs \
     --manifest-in 01_data/ggdc_benchmark/milestone2_benchmark_manifest.tsv \
     --local-tsv 04_results/benchmark_selection/milestone2_local_baseline.tsv \
     --out-tsv 01_data/ggdc_benchmark/milestone2_ggdc_filled.tsv \
     --require-complete
   ```
3. **Score all parameter profiles & fit calibrated GLM**:
   ```bash
   mamba run -n dddh Rscript 02_scripts/R/evaluate_sweep_against_ggdc.R \
     --ggdc-filled-tsv 01_data/ggdc_benchmark/milestone2_ggdc_filled.tsv \
     --profiles-dir 04_results/benchmark_selection/sweep_profiles \
     --out-dir 04_results/ggdc_profile_evaluation
   ```
4. **Supplement S2 boundary pairs non-destructively** (optional extra folder of congeneric assemblies):
   ```bash
   mamba run -n dddh Rscript 02_scripts/R/select_benchmark_panel.R \
     --supplement-genome-dir 01_data/supplemental_s2_genomes
   ```
