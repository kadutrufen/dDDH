# `dDDH` — Local GBDP Formula 2 ($d_4$)-Based dDDH Estimator

A reproducible, high-throughput, CLI- and Nextflow-ready genomic distance and digital DNA–DNA hybridization (dDDH) estimation toolkit combining a pure-`std` Rust GBDP alignment/trimming core (`dddh-core`), `R` statistical calibration and phylogenetics, and lock-free shared-cache orchestration.

---

## Scientific Positioning & Scope

- **Transparent Formulation:** Computes raw whole-genome **Genome BLAST Distance Phylogeny (GBDP)** intergenomic distances ($d_0$, $d_4$ [Formula 2], $d_6$) and $|\Delta\text{G+C}|$ using reciprocal local alignments resolved by **greedy-with-trimming** overlap exclusion (Henz et al. 2005; Auch et al. 2010a; Meier-Kolthoff et al. 2013).
- **True GBDP vs. ANIb Window Slicing:** Genomes are **never** shredded into 1,000 bp / 1,020 bp sliding windows (which computes ANIb, not GBDP). Full canonical contigs are aligned reciprocally and trimmed at base-level `BTOP` coordinates (`btop_exact`) or proportional/query-only spans.
- **Honest Milestone Separation:**
  - **Milestone 1 / 1.5 (Complete):** Deterministic canonical FASTA SHA-256 hashing (`genome_sha256`), symmetric unordered pair primitive (`pair_id`), reciprocal `blastn` and `nucmer --maxmatch` engines, exact `BTOP` greedy-with-trimming, biological QC flags (`qc_flags`), 2D `skani` `(ANI, AF)` prefiltering, pure-Rust `SplitMix64` HSP bootstrapping (`--bootstrap`), unified `dddh` CLI wrapper, SQLite + Apache Parquet caching, FastME trees, and 50-batch Nextflow concurrency.
  - **Milestone 2 (Pilot Verified n=8; Upper-Range Expansion Queued):** First 8 real GGDC 3.0 results (`01_data/ggdc_benchmark/pilot_8pairs_ggdc_filled.tsv`) yielded near-exact Formula 2 distance parity (`w38_btop_exact_aln_len_dust_no`: $d_4$ $r = 0.999990$, $\text{MAE} = 0.000198$) and `0.1066%` LOO-CV dDDH% MAE under `logit(dDDH/100) ~ log(d)`. A 4-hub upload bundle (`01_data/ggdc_benchmark/milestone2_dense_hubs_manifest.tsv`, curated across 633 genomes via `select_dense_star_hubs.R`) queues 48 additional pairs (`S1_upper_75_98_dddh = 16`, `S2_species_boundary = 15`, `S3_intragenus_distinct = 17`) for final `n=56` GLM sign-off. Zero unverified web-server GLM coefficients are hardcoded.

---

## Architecture

```
FASTA QC + SHA256  ──▶  [Optional 2D skani Prefilter: --prefilter-ani / --prefilter-af]
                                │
                                ▼
                  [Modular Aligner Trait: dddh-core]
           blastn (default streaming BTOP) | nucmer (--engine nucmer)
                                │
                                ▼
             [Greedy-with-Trimming HSP Resolver + --bootstrap]
         (btop_exact | btop_query_only | interval_proportional | greedy_drop)
                                │
                                ▼
            [Lock-Free JSON Pair Cache] ──▶ [cache_store.R -> SQLite + Parquet]
                                │
                                ▼
          [calibrate_dddh.R (GLM Fit/Predict)] + [cluster_and_tree.R (FastME)]
```

Key design invariants verified on every build:
- **Input-order symmetry:** Canonical sorting by `genome_sha256` guarantees bit-for-bit identical `d0`, `d4`, `d6`, and `pair_id`-seeded bootstrap intervals for `(A, B)` vs `(B, A)`, plus contig-order/header/line-wrapping invariance (`d(X, reorder(X)) == 0.0`).
- **Flag, never distort raw distances:** Biological warnings (`LOW_COVERAGE_D4_UNRELIABLE`, `SKANI_HIGH_ANI_LOW_AF`, `DELTA_GC_GT_1PCT`, `SIZE_ASYMMETRY_GT_2X`) populate `qc_flags` while raw `d0/d4/d6` remain unmutated. By default, `cluster_and_tree.R` masks `mean_cov < 0.05` entries to `1.0` inside the tree/clustering matrix (`--low-cov-d4-action mask_to_one`) so ~1% conserved rRNA islands do not merge cross-phylum genomes.
- **Concurrent safety:** Per-genome BLASTDBs (`blastdb/<genome_sha256>/.ready`) and pair JSON caches commit via atomic temp-file rename; `cache_store.R` uses SQLite WAL + `ON CONFLICT` rules that never overwrite verified `OK` rows with `PREFILTERED_*` placeholders.

---

## Installation

### Prerequisites
- `mamba` or `conda`
- Rust toolchain (`rustc` / `cargo`, offline `std`-only build — zero crates downloaded)

### One-Command Setup (Workstation or HPC / MetaCentrum)

```bash
git clone https://github.com/kadutrufen/dDDH.git
cd dDDH
bash 05_admin/setup_metacentrum.sh
```

`setup_metacentrum.sh` provisions the pinned `dddh` Conda/Mamba environment from [`05_admin/environment.yml`](05_admin/environment.yml) (`blast=2.16.0`, `skani=0.3.2`, `mummer4=4.0.1`, `mmseqs2`, `nextflow>=24.04`, `openjdk=21`, `sqlite>=3.45`, `r-base>=4.4` + `ape`/`arrow`/`data.table`/`RSQLite`), compiles the release Rust binary with `cargo build --release`, installs `dddh-core` and symlinks `dddh` into `$CONDA_PREFIX/bin`, and executes the strict verification suite.

Activate the environment before interactive use:

```bash
mamba activate dddh
dddh version
```

---

## Quickstart CLI Examples (`dddh`)

```bash
# 1. Inspect resolved toolchain & Rust core versions
dddh version

# 2. Pairwise dDDH distance estimation with 100 trimmed-HSP bootstrap replicates
dddh pair \
  --fasta-a genome_A.fna \
  --fasta-b genome_B.fna \
  --bootstrap 100 \
  --ani \
  --out results/pair_ab.tsv \
  --manifest results/pair_ab.manifest.json

# 3. Query one assembly against a genome folder using GGDC 3.0-aligned BLAST+ parameters + skani prefiltering
dddh query \
  --query isolate.fna \
  --targets reference_dir/ \
  --word-size 38 \
  --hsp-len-metric aln_len \
  --prefilter-ani 80.0 \
  --prefilter-af 10.0 \
  --jobs 8 \
  --out results/query_hits.tsv

# 4. End-to-end all-vs-all: compute GBDP + ANI + bootstrap, calibrate (with empirical .rds),
#    sync SQLite/Parquet cache, and infer a FastME Newick tree + species clusters
dddh all-vs-all \
  --inputs clade_assemblies/ \
  --include-self \
  --ani \
  --bootstrap 100 \
  --jobs 16 \
  --out results/clade_ava.tsv \
  --calibrate-model models/ggdc3_glm.rds \
  --sync-sqlite 04_results/pair_cache.sqlite \
  --parquet-out results/clade_ava.parquet \
  --build-tree \
  --d4-cutoff 0.06

# 5. Pair-manifest batch execution
dddh batch \
  --manifest-in pairs_manifest.tsv \
  --jobs 16 \
  --word-size 38 \
  --bootstrap 100 \
  --sync-sqlite 04_results/pair_cache.sqlite \
  --out results/batch_out.tsv

# 6. Nextflow concurrent batch orchestration (local workstation or MetaCentrum PBS Pro)
nextflow run 02_scripts/workflows/dddh_pipeline.nf \
  -c 02_scripts/workflows/nextflow.config \
  -profile local \
  --pairs_manifest pairs_manifest.tsv \
  --batch_size 25 \
  --word_size 38 \
  --bootstrap 100 \
  --build_tree true
```

### GGDC 3.0 Benchmark & Calibration Bridge (Milestone 2)

```bash
# Step A1 (Large Inventories): Select 3-5 dense star-hub GGDC 3.0 jobs from a skani triangle scan
Rscript 02_scripts/R/select_dense_star_hubs.R \
  --genome-dir 01_data/bacterial_genomes \
  --skani-tsv 04_results/benchmark_selection_v2/skani_all_genomes_v2.tsv \
  --exclude-filled-tsv 01_data/ggdc_benchmark/pilot_8pairs_ggdc_filled.tsv \
  --num-hubs 4 --max-refs-per-hub 12 \
  --out-manifest 01_data/ggdc_benchmark/milestone2_dense_hubs_manifest.tsv

# Step A2: Build GGDC 3.0 star-hub upload bundles (1 query vs <=75 references; Ctrl+A in references/)
Rscript 02_scripts/R/prepare_ggdc_submissions.R \
  --manifest-in 01_data/ggdc_benchmark/milestone2_dense_hubs_manifest.tsv \
  --out-dir 04_results/ggdc_upload_bundles_v2

# Step B: Ingest 15-column GGDC 3.0 CSV exports -> filled benchmark TSV
Rscript 02_scripts/R/ingest_ggdc_results.R \
  --ggdc-csv-dir 04_results/ggdc_results \
  --manifest-in 01_data/ggdc_benchmark/milestone2_benchmark_manifest.tsv \
  --local-tsv 04_results/benchmark_selection/sweep_profiles/word_size_38.tsv \
  --matched-only \
  --out-tsv 01_data/ggdc_benchmark/pilot_8pairs_ggdc_filled.tsv

# Step C: Score parameter sweep profiles (Stage A) & fit log-distance GLMs + Prob(DDH >= 70%) (Stage B)
bash 02_scripts/tests/run_ggdc_stage_a_microsweep.sh --jobs 8
Rscript 02_scripts/R/calibrate_dddh.R \
  --mode fit --transform log --calibration-label PILOT_FIT_N8_AWAITING_UPPER_RANGE \
  --local-tsv 04_results/ggdc_pilot_eval/profiles/w38_btop_exact_aln_len_dust_no.tsv \
  --benchmark-tsv 01_data/ggdc_benchmark/pilot_8pairs_ggdc_filled.tsv \
  --model-rds 04_results/ggdc_pilot_eval/pilot_8pairs_glm.rds \
  --out-json 04_results/ggdc_pilot_eval/pilot_8pairs_glm_fit.json
```

---

## Empirical Benchmarks

Evaluated across a clade-balanced **48-pair stratified real bacterial panel** (**59** unique assemblies spanning **14+** clades; `S1_subspecies_high_ani = 14`, `S2_species_boundary = 6`, `S3_intragenus_distinct = 21`, `S4_stress_artifact_distant = 7`) using `dddh-core batch --jobs 18 --threads-per-blast 1`:

| Engine / Parameter Profile | Wall Time (ms) | Wall Speedup vs Baseline | Summed Align CPU (ms) | All-48 Mean $\|\Delta d_4\|$ | All-48 Mean $\|\Delta d_0\|$ | S2 ($n=6$) Mean $\|\Delta d_4\|$ | S2 ($n=6$) Max $\|\Delta d_4\|$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `baseline` (`blastn`, `word_size=11`, `btop_exact`) | 770,607 | 1.00x | 8,696,925 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| `word_size_28` (`dust=no`, `btop_exact`) | 50,608 | 15.23x | 370,463 | 0.02774 | 0.04276 | 0.00366 | 0.01150 |
| `word_size_38` (`dust=no`, `btop_exact`) | 29,917 | 25.76x | 286,700 | 0.03562 | 0.06146 | 0.00444 | 0.01418 |
| `word_size_38_dust_soft` (`dust=20 64 1`) | 29,234 | 26.36x | 320,366 | 0.03563 | 0.06171 | 0.00445 | 0.01427 |
| `word_size_46` (`dust=no`, `btop_exact`) | 25,707 | 29.98x | 264,913 | 0.03801 | 0.08362 | 0.00483 | 0.01551 |
| `engine_nucmer` (`nucmer --maxmatch`, `interval_proportional`) | 91,402 | 8.43x | 1,220,656 | 0.05556 | 0.08799 | 0.00711 | 0.01827 |

Additional verified runtime metrics:
- **8-Pair Real GGDC 3.0 Pilot Verification (Stage A & Stage B):**
  - *Stage A (Distance Parity):* `w38_btop_exact_aln_len_dust_no` (`--word-size 38 --hsp-len-metric aln_len --trim-mode btop_exact --dust no`, BLAST+ default `2/-3`) reproduced GGDC 3.0 Formula 2 ($d_4$) with Pearson $r = 0.999990$, $\text{MAE} = 0.000198$, $\text{RMSE} = 0.000249$, $\max|\Delta d_4| = 0.000425$ (vs `word_size=11` MAE `0.029584` / max `0.211177` and legacy `-1/-3` MAE `0.018518`). `w38_btop_query_only_mean_dust_soft` matched Formula 1 ($d_0$) with $\text{MAE} = 0.000055$ ($r = 1.000000$).
  - *Stage B (GLM Calibration, `PILOT_FIT_N8_AWAITING_UPPER_RANGE`):* `logit(dDDH/100) ~ log(d)` (interior $(0,1)$ fit + exact boundary physics `d <= 0 -> 100%`, `d >= 1 -> 0%`) achieved Formula 2 LOO-CV MAE `0.1066%` (RMSE `0.1463%`, in-sample `0.0855%`) vs `2.6884%` for linear `logit ~ d`, while linear-logit `prob_dddh_ge_70_f2` achieved LOO-CV MAE `0.3610%`.
  - *Upper-Range 4-Hub Expansion (`633` genomes scanned with `skani` in `8.08 s`):* `01_data/ggdc_benchmark/milestone2_dense_hubs_manifest.tsv` queues `48` pairs across `41` genomes (`16` S1 upper `97.5%–99.89%` ANI, `15` S2 boundary, `17` S3 distinct) in `4` GGDC 3.0 star-hub jobs.
- **Pure-Rust HSP Bootstrapping (`--bootstrap 100`):** Added **6 ms** summed bootstrap CPU time across all 48 pairs (`30,358 ms` vs `32,604 ms` wall clock with `--word-size 38`); `48/48` point estimates fell inside their 95% empirical intervals (`d4_boot_sd` median `0.000738`, max `0.064954`).
- **50-Batch Concurrent Shared-Cache Stress Test (`02_scripts/tests/stress_test_50_batches.sh`):** Executed 50 overlapping 4-pair batches (**200** total pair evaluations spanning **55** unique pairs from **12** genomes, `maxForks = 20`, `--word-size 38 --bootstrap 100`) in **22.402 s** wall clock (`527,048 KB` Nextflow Peak RSS), achieving a `44%` (`88/200`) cache-hit rate across overlapping waves with **0** corrupted JSONs (`55/55` valid), **0** incomplete BLASTDB dirs (`12/12` `.ready`), **0** leftover `.tmp.*` files, **0.0** spread across duplicate evaluations, and **50/50** SQLite run records synced cleanly.

---

## Repository Layout & Release Verification

| Directory / File | Purpose |
| :--- | :--- |
| [`02_scripts/cli/dddh`](02_scripts/cli/dddh) | Unified end-user CLI wrapper integrating Rust core + R downstream post-processing |
| [`02_scripts/core_rust/`](02_scripts/core_rust/Cargo.toml) | Zero-dependency Rust core (`blast_aligner`, `mummer_aligner`, `hsp_trimming`, `skani_prefilter`, `pair_cache`, `output_manifest`) |
| [`02_scripts/R/`](02_scripts/R/) | R scripts for SQLite/Parquet sync, GGDC submission bundling/ingestion/Pareto scoring, GLM calibration, and FastME trees |
| [`02_scripts/workflows/`](02_scripts/workflows/dddh_pipeline.nf) | Nextflow DSL2 pipeline (`local` and `pbs_metacentrum` profiles) |
| [`02_scripts/tests/`](02_scripts/tests/run_tests.sh) | Strict integration suite (`run_tests.sh --strict-env`), parameter sweep, and 50-batch stress test |
| [`03_docs/SPEC.md`](03_docs/SPEC.md) | Mathematical specification, trimming rules, cache layout, and QC guardrail definitions |
| [`03_docs/DECISIONS.md`](03_docs/DECISIONS.md) | Architectural decision register and empirical trade-off ledger |
| [`05_admin/verify_and_push.sh`](05_admin/verify_and_push.sh) | Fail-closed 6-gate release & push verifier (see [`05_admin/README_RELEASE_GATE.md`](05_admin/README_RELEASE_GATE.md)) |
