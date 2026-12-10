# `dDDH` — Local GBDP Formula 2 ($d_4$)-Based dDDH Estimator

[![CI](https://github.com/kadutrufen/dDDH/actions/workflows/ci.yml/badge.svg)](https://github.com/kadutrufen/dDDH/actions/workflows/ci.yml)

A reproducible, high-throughput, CLI- and Nextflow-ready genomic distance and digital DNA–DNA hybridization (dDDH) estimation toolkit combining a pure-`std` Rust GBDP alignment/trimming core (`dddh-core`), `R` statistical calibration and phylogenetics, and lock-free shared-cache orchestration.

---

## Scientific Positioning & Scope

- **Transparent Formulation:** Computes raw whole-genome **Genome BLAST Distance Phylogeny (GBDP)** intergenomic distances ($d_0$, $d_4$ [Formula 2], $d_6$) and $|\Delta\text{G+C}|$ using reciprocal local alignments resolved by **greedy-with-trimming** overlap exclusion (Henz et al. 2005; Auch et al. 2010a; Meier-Kolthoff et al. 2013).
- **True GBDP vs. ANIb Window Slicing:** Genomes are **never** shredded into 1,000 bp / 1,020 bp sliding windows (which computes ANIb, not GBDP). Full canonical contigs are aligned reciprocally and trimmed at base-level `BTOP` coordinates (`btop_exact`) or proportional/query-only spans.
- **Honest Milestone Separation:**
  - **Milestone 1 / 1.5 (Complete):** Deterministic canonical FASTA SHA-256 hashing (`genome_sha256`), symmetric unordered pair primitive (`pair_id`), reciprocal `blastn` and `nucmer --maxmatch` engines, exact `BTOP` greedy-with-trimming, biological QC flags (`qc_flags`), 2D `skani` `(ANI, AF)` prefiltering, pure-Rust `SplitMix64` HSP bootstrapping (`--bootstrap`), unified `dddh` CLI wrapper, SQLite + Apache Parquet caching, FastME trees, and 50-batch Nextflow concurrency.
  - **Milestone 2 (Complete — Validated on `n = 56` Real GGDC 3.0 Pairs):** Validated across 56 unique bacterial pairs (`25.4%–99.4%` Formula 2 dDDH; [milestone2_n56_ggdc_filled.tsv](01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv)) spanning the species and subspecies boundaries (`DEC-007` **ALL GATES PASS**). Default `--preset ggdc3` (`--word-size 38 --hsp-len-metric aln_len --trim-mode btop_query_only --dust no --soft-masking false`) achieves $d_4$ Pearson $r = 0.999992$, $\text{MAE} = 0.000355$ ($\max |\Delta d_4| = 0.001137$), and LOO-CV Formula 2 dDDH% $\text{MAE} = 0.0596\%$ (95% LoA `[-0.1656%, +0.1658%]`, `100.00%` [56/56] species & subspecies concordance) using the **pure-Rust embedded model** (`--calibrate`, zero R runtime required; matches [`ggdc3_calibrated_n56.rds`](02_scripts/R/models/ggdc3_calibrated_n56.rds) to `0.000100%` max diff).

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
            [Lock-Free JSON Pair Cache] ──▶ [Native Rust --calibrate (Zero-R)]
                                │
                                ▼
       [Optional R: SQLite/Parquet Sync + Custom GLM + FastME Trees]
```

Key design invariants verified on every build:
- **Input-order symmetry:** Canonical sorting by `genome_sha256` guarantees bit-for-bit identical `d0`, `d4`, `d6`, and `pair_id`-seeded bootstrap intervals for `(A, B)` vs `(B, A)`, plus contig-order/header/line-wrapping invariance (`d(X, reorder(X)) == 0.0`).
- **Flag, never distort raw distances:** Biological warnings (`LOW_COVERAGE_D4_UNRELIABLE`, `SKANI_HIGH_ANI_LOW_AF`, `DELTA_GC_GT_1PCT`, `SIZE_ASYMMETRY_GT_2X`) populate `qc_flags` while raw `d0/d4/d6` remain unmutated. By default, `cluster_and_tree.R` masks `mean_cov < 0.05` entries to `1.0` inside the tree/clustering matrix (`--low-cov-d4-action mask_to_one`) so ~1% conserved rRNA islands do not merge cross-phylum genomes.
- **Concurrent safety:** Per-genome BLASTDBs (`blastdb/<genome_sha256>/.ready`) and pair JSON caches commit via atomic temp-file rename; `cache_store.R` uses SQLite WAL + `ON CONFLICT` rules that never overwrite verified `OK` rows with `PREFILTERED_*` placeholders.

---

### Installation & Bioconda Packaging

The runtime core (`dddh` + `dddh-core`) is **ultra-lean** and requires only `BLAST+` (`blast >=2.12`) and `skani >=0.3` — **no R runtime is required** for `--preset ggdc3 --calibrate`, `--bootstrap`, or `--ani`. R packages (`ape`, `DBI`, `RSQLite`, `data.table`, `ggplot2`, `optparse`, `jsonlite`, optional `arrow`) are only invoked when using `--sync-sqlite`, `--parquet-out`, `--build-tree`, `--calibrate-model <rds>`, or validation/plotting scripts.

- **Bioconda Recipe (`v0.1.0`):** Ready in [`05_admin/bioconda/meta.yaml`](05_admin/bioconda/meta.yaml) and [`05_admin/bioconda/build.sh`](05_admin/bioconda/build.sh) (`PKG_NAME="dddh"`, verified offline Rust build + `$PREFIX/share/dddh` layout with zero-R `dddh pair --calibrate` test).

#### Prerequisites (Full Dev / Pipeline Setup)
- `mamba` or `conda`
- Rust toolchain (`rustc` / `cargo`, offline `std`-only build — zero crates downloaded)

#### One-Command Full Environment Setup (Workstation or HPC / MetaCentrum)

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

# 2. One-command calibrated pairwise estimation (default --preset ggdc3 + bundled GGDC 3.0 n=56 model):
#    emits d0/d4/d6, dDDH% F1/F2/F3, GGDC-matched Model C.I.s, Prob(DDH >= 70%), borderline_70_flag, & qc_flags
dddh pair \
  --fasta-a genome_A.fna \
  --fasta-b genome_B.fna \
  --calibrate \
  --bootstrap 100 \
  --ani \
  --out results/pair_ab.tsv \
  --manifest results/pair_ab.manifest.json

# 3. Query one assembly against a genome folder using default --preset ggdc3 + skani 2D prefiltering
dddh query \
  --query isolate.fna \
  --targets reference_dir/ \
  --calibrate \
  --prefilter-ani 80.0 \
  --prefilter-af 5.0 \
  --jobs 8 \
  --out results/query_hits.tsv

# 4. End-to-end all-vs-all: compute GBDP + ANI + bootstrap + native zero-R calibration,
#    and optionally sync SQLite/Parquet cache & infer a FastME Newick tree + species clusters (70% cutoff d4=0.0364)
dddh all-vs-all \
  --inputs clade_assemblies/ \
  --include-self \
  --ani \
  --bootstrap 100 \
  --jobs 16 \
  --out results/clade_ava.tsv \
  --calibrate \
  --sync-sqlite 04_results/pair_cache.sqlite \
  --parquet-out results/clade_ava.parquet \
  --build-tree

# 5. Pair-manifest batch execution
dddh batch \
  --manifest-in pairs_manifest.tsv \
  --jobs 16 \
  --calibrate \
  --bootstrap 100 \
  --sync-sqlite 04_results/pair_cache.sqlite \
  --out results/batch_out.tsv

# 6. Nextflow concurrent batch orchestration (local workstation or MetaCentrum PBS Pro; defaults to preset ggdc3)
nextflow run 02_scripts/workflows/dddh_pipeline.nf \
  -c 02_scripts/workflows/nextflow.config \
  -profile local \
  --pairs_manifest pairs_manifest.tsv \
  --batch_size 25 \
  --bootstrap 100 \
  --calibrate true \
  --build_tree true

# 7. MetaCentrum PBS Pro cluster smoke verification (uses $SCRATCHDIR cache + native --profile local mode)
bash 05_admin/test_metacentrum_pbs.sh --profile pbs_metacentrum
```

### Independent External Out-of-Sample Holdout Validation (`n = 35`, Zero Refitting — ALL PASS)

Evaluated the frozen `GGDC3_VALIDATED_N56` native Rust model strictly out-of-sample (`refit_performed = FALSE`, `0` overlap with `milestone2_n56_manifest.tsv` by stem or normalized isolate key, `0` QC warning flags) across **35** unseen pairs spanning **40** unique genomes, **5** star hubs, **4 genera** (*Streptomyces* [17], *Pseudarthrobacter* [9], *Microbacterium* [5], *Clostridium* [4]), GC **`30.88%–71.47%`**, and official GGDC 3.0 Formula 2 dDDH **`22.6%–99.9%`** (including **11** pairs inside `[60%, 80%]` dDDH, filling `[65%, 70%)` at `67.3%` and `[70%, 75%]` across `71.2%–72.6%`):
- **Tracked pre-registered artifacts:** [`holdout_external_manifest.tsv`](01_data/ggdc_benchmark/holdout_external_manifest.tsv), [`holdout_external_local_predictions.tsv`](01_data/ggdc_benchmark/holdout_external_local_predictions.tsv), and official ingested GGDC 3.0 ground truth [`holdout_external_ggdc_filled.tsv`](01_data/ggdc_benchmark/holdout_external_ggdc_filled.tsv).

| Metric | Overall `r` (`n = 35`) | Overall MAE | Overall RMSE | Overall Max Err | Overall 95% LoA | Boundary `[60%, 80%]` MAE (`n = 11`) | Boundary Max Err |
| :--- | ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| `d0` (Formula 1 dist.) | `0.999952` | `0.004469` | `0.005145` | `0.012330` | `[-0.009538, +0.000600]` | `0.002677` | `0.003187` |
| **`d4` (Formula 2 dist.)** | **`0.999989`** | **`0.000485`** | **`0.000649`** | **`0.001482`** | **`[-0.000402, +0.001354]`** | **`0.000197`** | **`0.000378`** |
| `d6` (Formula 3 dist.) | `0.999974` | `0.003695` | `0.004172` | `0.009589` | `[-0.007546, +0.000156]` | `0.002453` | `0.002955` |
| `dddh_f1_pct` (F1) | `0.999981` | `0.0972 pp` | `0.1274 pp` | `0.2771 pp` | `[-0.2834, +0.1769] pp` | `0.0661 pp` | `0.2166 pp` |
| **`dddh_f2_pct` (F2 primary)** | **`0.999995`** | **`0.0628 pp`** | **`0.0746 pp`** | **`0.2002 pp`** | **`[-0.1360, +0.1577] pp`** | **`0.0535 pp`** | **`0.1093 pp`** |
| `dddh_f3_pct` (F3) | `0.999988` | `0.0814 pp` | `0.1001 pp` | `0.2094 pp` | `[-0.2153, +0.1746] pp` | `0.0570 pp` | `0.1354 pp` |
| `Prob(DDH >= 70%)` (F2) | `0.999998` | `0.0532 pp` | `0.0904 pp` | `0.3324 pp` | `[-0.1227, +0.2011] pp` | `0.0776 pp` | `0.1623 pp` |

- **Uncertainty & taxonomic concordance (F2):** Model C.I. MAE **`0.1331 pp`** (`ci_low`) / **`0.2106 pp`** (`ci_high`), mean width `5.107 pp` vs. GGDC `5.086 pp` (**`100.0%` [35/35]** empirical GGDC point coverage; **`11/11`** inside `[60%, 80%]`); **70% species concordance `100.00%`** (`35/35`, $\kappa = 1.0000$, TP=12 TN=23 FP=0 FN=0; `29/29` non-grey `[<67%, >73%]`); **79% subspecies concordance `100.00%`** (`35/35`, $\kappa = 1.0000$, TP=2 TN=33 FP=0 FN=0).
- **Reproduce evaluation & Figure 1 (`n = 56 + 35 = 91`):**
```bash
Rscript 02_scripts/R/evaluate_external_holdout.R \
  --require-complete \
  --ggdc-csv-dir 04_results/ggdc_holdout_results \
  --manifest-in 01_data/ggdc_benchmark/holdout_external_manifest.tsv \
  --local-tsv 01_data/ggdc_benchmark/holdout_external_local_predictions.tsv \
  --out-dir 04_results/ggdc_holdout_evaluation

Rscript 02_scripts/R/plot_ggdc_validation.R \
  --holdout-pairs-tsv 04_results/ggdc_holdout_evaluation/holdout_pair_comparison.tsv
```

### GGDC 3.0 Benchmark & Calibration Bridge (Milestone 2 `n = 56`)

```bash
# Re-run the full n = 56 fast Stage A parameter sweep, LOO-CV calibration, and Stage A/B/C report
bash 02_scripts/tests/run_ggdc_n56_validation.sh --jobs 18

# Standalone Stage C + DEC-007 validation against a calibrated TSV
Rscript 02_scripts/R/validate_benchmark.R \
  --local-tsv 04_results/ggdc_n56_validation/w38_btop_query_only_aln_len_dust_no_calibrated.tsv \
  --benchmark-tsv 01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv \
  --out-dir 04_results/ggdc_n56_validation/validation_report_btop_query_only_insample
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
- **Milestone 2 `n = 56` Real GGDC 3.0 Validation (`25.4%–99.4%` F2 dDDH, `DEC-007` ALL PASS):**
  - *Stage A (Fast Parameter Sweep, 56 pairs, `--jobs 18 --bootstrap 100`):*

| Profile | $d_4$ $r$ | $d_4$ MAE | $d_4$ max | $d_0$ MAE | $d_6$ MAE | LOO-CV F2 MAE | Wall (ms) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`w38_btop_query_only_aln_len_dust_no` (`--preset ggdc3`)** | **`0.999992`** | **`0.000355`** | **`0.001137`** | **`0.003693`** | **`0.003112`** | **`0.0596%`** | **`57,349`** |
| `w38_btop_exact_aln_len_dust_soft` | `0.999971` | `0.000496` | `0.001679` | `0.004753` | `0.004348` | `0.2417%` | `49,830` |
| `w38_btop_exact_aln_len_dust_no` | `0.999970` | `0.000499` | `0.001628` | `0.004535` | `0.004153` | `0.2377%` | `47,791` |
| `w46_btop_exact_aln_len_dust_no` | `0.996847` | `0.002166` | `0.032496` | `0.022973` | `0.019352` | `0.9941%` | `45,629` |
| `w28_btop_exact_aln_len_dust_no` | `0.987552` | `0.003441` | `0.067805` | `0.018105` | `0.014527` | `0.9538%` | `97,412` |
| `w38_btop_query_only_mean_dust_soft` | `0.999134` | `0.003970` | `0.010045` | `0.000149` | `0.002783` | `0.6135%` | `56,891` |
| `w38_btop_exact_mean_dust_no` | `0.998989` | `0.004375` | `0.009949` | `0.007359` | `0.004153` | `0.7465%` | `55,772` |
| `engine_nucmer` (`interval_proportional`) | `0.990112` | `0.012376` | `0.046101` | `0.028267` | `0.018086` | `2.0633%` | `211,985` |

  - *Stage B (`GGDC3_VALIDATED_N56`, `logit(dDDH/100) ~ log(d)` + Model C.I. Envelope, embedded in native Rust):* Formula 2 LOO-CV dDDH% MAE **`0.0596%`** (in-sample `0.0575%`, LOO-CV RMSE `0.0838%`, 95% LoA `[-0.1656%, +0.1658%]`, vs linear `logit ~ d` LOO-CV MAE `7.7350%`), `100.00%` (`56/56` overall & `55/55` non-grey `[65%, 75%]`) species concordance, `100.00%` (`56/56`) subspecies concordance, Model C.I. LOO-CV MAE `0.1364%` (`ci_low`) / `0.1525%` (`ci_high`) (`0.1307%` / `0.1465%` in-sample, `100%` GGDC point coverage), and `Prob(DDH >= 70%)` LOO-CV MAE `0.0806%` (`0.1792%`/`0.1608%` LOO-CV MAE on F1/F3 dDDH%). Native Rust `dddh-core --calibrate` matches R `calibrate_dddh.R` across all 56 pairs to **`0.000100%` max diff** (`0` flag mismatches).
  - *Stage C (`skani` 2D Prefilter Grid):* **0 false negatives (`100%` recall)** across all 36 reliable (`mean_cov >= 0.05`) `dDDH > 50%` pairs from `(ANI=75%, AF=0%)` through `(ANI=85%, AF=20%)`; `--prefilter-af >= 5%` safely excludes the 1.55%-coverage mobile-element artifact (`GCA_003243975.1` vs `GCA_003244105.1`).
- **Pure-Rust HSP Bootstrapping (`--bootstrap 100`):** Added **6 ms** summed bootstrap CPU time across all 48 pairs (`30,358 ms` vs `32,604 ms` wall clock with `--word-size 38`); `48/48` point estimates fell inside their 95% empirical intervals (`d4_boot_sd` median `0.000738`, max `0.064954`).
- **50-Batch Concurrent Shared-Cache Stress Test (`02_scripts/tests/stress_test_50_batches.sh`):** Executed 50 overlapping 4-pair batches (**200** total pair evaluations spanning **55** unique pairs from **12** genomes, `maxForks = 20`, `--word-size 38 --bootstrap 100`) in **22.402 s** wall clock (`527,048 KB` Nextflow Peak RSS), achieving a `44%` (`88/200`) cache-hit rate across overlapping waves with **0** corrupted JSONs (`55/55` valid), **0** incomplete BLASTDB dirs (`12/12` `.ready`), **0** leftover `.tmp.*` files, **0.0** spread across duplicate evaluations, and **50/50** SQLite run records synced cleanly.

### All-vs-All Genome Scaling (`N = 2 -> 128`, 4 Tracks, `--preset ggdc3 --jobs 18 --threads-per-blast 1 --no-cache`)

Evaluated across nested `2 -> 4 -> 8 -> 16 -> 32 -> 64 -> 128` ladders (`1` to `8,128` unordered pairs, `--calibrate --ani --bootstrap 100`, pure `std::thread::scope` parallel `makeblastdb` staging + Longest-Processing-Time-first pair dispatch) via [`02_scripts/tests/benchmark_genome_scaling.sh`](02_scripts/tests/benchmark_genome_scaling.sh):
- **Cohort Ladders:**
  - *Microbacterium* (`~3.5 Mb`, mean `3.46 Mb` at `N = 128`, GC `69.2%`): 128 unique `genome_sha256` assemblies drawn from the 173 `.fna` cohort, seeded with `microbacterium_fma12` and its closest neighbors (`8.23%` pass rate at `N = 128` under `--prefilter-ani 80.0 --prefilter-af 5.0`).
  - *Streptomyces* (`~8.3–8.5 Mb` high-GC, mean `8.32 Mb` / GC `69.3%` at `N = 128`): auditing 180 clade candidates (`89` `.fasta` + `91` `.fa`) yielded **106** distinct *Streptomyces* assemblies (`74` duplicate `.fa` re-exports removed), keeping `N = 2..64` (`100%` through `N = 64`, `8.44–8.62 Mb`) purely *Streptomyces* and supplementing only slots `107..128` with the largest distinct `>=6 Mb` Actinobacteria (`6` assemblies including `10.10 Mb` *Streptacidiphilus*) and `16` largest remaining `>=6 Mb` genomes (`17.96%` pass rate at `N = 128` under `--prefilter-ani 85.0 --prefilter-af 5.0`).

| Track | $N$ | Pairs (`OK` / Total) | Wall (s) | Peak RSS (MB) | `skani` (ms) | `makedb` (ms) | Rust Overhead (%) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `microbacterium_prefiltered` | 2 | 1 / 1 | 3.25 | 154.5 | 21 | 74 | 0.440% |
| `microbacterium_prefiltered` | 4 | 6 / 6 | 4.09 | 154.8 | 26 | 77 | 0.557% |
| `microbacterium_prefiltered` | 8 | 28 / 28 | 9.13 | 161.5 | 40 | 77 | 0.595% |
| `microbacterium_prefiltered` | 16 | 47 / 120 | 12.38 | 161.7 | 66 | 100 | 0.680% |
| `microbacterium_prefiltered` | 32 | 61 / 496 | 19.33 | 258.9 | 162 | 144 | 0.729% |
| `microbacterium_prefiltered` | 64 | 148 / 2,016 | 37.43 | 485.5 | 404 | 285 | 0.733% |
| `microbacterium_prefiltered` | 128 | 669 / 8,128 | 162.13 | 930.9 | 1,265 | 510 | 0.853% |
| `microbacterium_unprefiltered` | 2 | 1 / 1 | 3.31 | 154.1 | 23 | 101 | 0.437% |
| `microbacterium_unprefiltered` | 4 | 6 / 6 | 4.05 | 154.9 | 26 | 84 | 0.545% |
| `microbacterium_unprefiltered` | 8 | 28 / 28 | 9.40 | 161.5 | 48 | 72 | 0.569% |
| `microbacterium_unprefiltered` | 16 | 120 / 120 | 21.68 | 161.8 | 67 | 79 | 0.561% |
| `microbacterium_unprefiltered` | 32 | 496 / 496 | 81.77 | 261.0 | 162 | 162 | 0.519% |
| `microbacterium_unprefiltered` | 64 | 2,016 / 2,016 | 298.68 | 488.5 | 398 | 286 | 0.525% |
| `microbacterium_unprefiltered` | 128 | 8,128 / 8,128 | 1,223.49 | 944.1 | 1,252 | 637 | 0.608% |
| `streptomyces_prefiltered` | 2 | 1 / 1 | 12.12 | 158.6 | 56 | 92 | 0.223% |
| `streptomyces_prefiltered` | 4 | 6 / 6 | 12.66 | 196.6 | 68 | 93 | 0.307% |
| `streptomyces_prefiltered` | 8 | 12 / 28 | 15.83 | 197.2 | 102 | 96 | 0.308% |
| `streptomyces_prefiltered` | 16 | 45 / 120 | 37.48 | 333.9 | 185 | 108 | 0.696% |
| `streptomyces_prefiltered` | 32 | 147 / 496 | 139.38 | 754.4 | 560 | 205 | 0.740% |
| `streptomyces_prefiltered` | 64 | 423 / 2,016 | 426.28 | 1,138.4 | 1,455 | 399 | 0.728% |
| `streptomyces_prefiltered` | 128 | 1,460 / 8,128 | 1,437.45 | 2,208.5 | 4,036 | 720 | 0.848% |
| `streptomyces_unprefiltered` | 2 | 1 / 1 | 12.11 | 158.1 | 58 | 96 | 0.223% |
| `streptomyces_unprefiltered` | 4 | 6 / 6 | 12.90 | 196.4 | 65 | 92 | 0.309% |
| `streptomyces_unprefiltered` | 8 | 28 / 28 | 22.48 | 197.5 | 95 | 111 | 0.526% |
| `streptomyces_unprefiltered` | 16 | 120 / 120 | 77.01 | 334.5 | 190 | 112 | 0.864% |
| `streptomyces_unprefiltered` | 32 | 496 / 496 | 301.72 | 754.0 | 496 | 198 | 1.105% |
| `streptomyces_unprefiltered` | 64 | 2,016 / 2,016 | 1,209.31 | 1,140.9 | 1,506 | 429 | 1.202% |
| `streptomyces_unprefiltered` | 128 | 8,128 / 8,128 | 3,954.98 | 2,222.7 | 4,668 | 801 | 1.067% |

- **Empirical Power-Law Exponents ($T \propto N^\alpha$ over $N \ge 16$):**
  - `microbacterium_prefiltered`: $\alpha = 1.21$ ($R^2 = 0.927$); `microbacterium_unprefiltered`: $\alpha = 1.93$ ($R^2 = 1.000$) — **`7.55x`** prefilter speedup at $N = 128$ (`162.13 s` vs `1,223.49 s`).
  - `streptomyces_prefiltered`: $\alpha = 1.74$ ($R^2 = 0.999$); `streptomyces_unprefiltered`: $\alpha = 1.91$ ($R^2 = 0.999$) — **`2.75x`** prefilter speedup at $N = 128$ (`1,437.45 s` vs `3,954.98 s`).
- **Parallel `makeblastdb` Staging Speedup (`microbacterium_prefiltered`, `--no-cache`, `--jobs 1` vs `18`):**
  - $N = 64$ (`57` staged genomes): `makedb_ms` dropped from `4,268 ms` to `285 ms` (**`14.98x`** staging speedup; `9.87x` total wall speedup `369.34 s -> 37.43 s`).
  - $N = 128$ (`117` staged genomes): `makedb_ms` dropped from `7,943 ms` to `510 ms` (**`15.58x`** staging speedup; `9.90x` total wall speedup `1,604.30 s -> 162.13 s`).
- **Visualization:** [`02_scripts/R/plot_scaling_benchmark.R`](02_scripts/R/plot_scaling_benchmark.R) renders the 3-panel publication figure (`genome_scaling_figure.{pdf,png}`): log-log wall-clock scaling + $O(N^2)$ reference, wall-equivalent phase share, and bounded Peak RSS (`<= 2,222.7 MB` through 8,128 pairs).
- **Zero-Retention Streaming FASTA QC & On-Demand Staging (Peak RSS Before vs. After):** Refactoring `GenomeQualityControl` to drop retained contig byte buffers and stream canonical FASTAs on demand (`stage_canonical_fasta_from_source`) eliminates linear $O(N)$ parent RAM growth (`--jobs 18 --threads-per-blast 1 --no-cache`, identical `ok_pairs` counts verified):

| Track | $N$ | `ok_pairs` (Before / After) | Peak RSS Before (MB) | Peak RSS After (MB) | RSS Reduction | Wall Before (s) | Wall After (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `microbacterium_prefiltered` | 64 | 148 / 148 | 485.51 | 161.93 | **-66.65%** (-323.58 MB) | 37.43 | 34.33 |
| `microbacterium_prefiltered` | 128 | 669 / 669 | 930.88 | 280.51 | **-69.87%** (-650.37 MB) | 162.13 | 155.58 |
| `streptomyces_prefiltered` | 64 | 423 / 423 | 1,138.41 | 811.70 | **-28.70%** (-326.71 MB) | 426.28 | 437.46 |
| `streptomyces_prefiltered` | 128 | 1,460 / 1,460 | 2,208.47 | 849.71 | **-61.53%** (-1,358.76 MB) | 1,437.45 | 1,451.77 |

---

## Repository Layout & Release Verification

| Directory / File | Purpose |
| :--- | :--- |
| [`02_scripts/cli/dddh`](02_scripts/cli/dddh) | Unified `$PREFIX`-aware CLI wrapper orchestrating Rust core + native `--calibrate` + optional R helpers |
| [`02_scripts/core_rust/`](02_scripts/core_rust/Cargo.toml) | Pure-`std` Rust core (`blast_aligner`, `mummer_aligner`, `hsp_trimming`, `skani_prefilter`, `calibration`, `pair_cache`, `output_manifest`) + embedded `GGDC3_VALIDATED_N56` asset |
| [`02_scripts/R/`](02_scripts/R/) | Optional R scripts for SQLite/Parquet sync, GGDC submission bundling/ingestion/Pareto scoring, external holdout curation/out-of-sample scoring (`select_external_holdout.R`, `evaluate_external_holdout.R`), custom `.rds` GLM fit/predict, FastME trees, and publication figure plotting (`plot_ggdc_validation.R`, `plot_scaling_benchmark.R`) |
| [`02_scripts/R/models/ggdc3_calibrated_n56.rds`](02_scripts/R/models/ggdc3_calibrated_n56.rds) | Validated `n = 56` GGDC 3.0 log-distance GLM + Model C.I. variance envelope bundle (+ [`ggdc3_calibrated_n56.json`](02_scripts/R/models/ggdc3_calibrated_n56.json) embedded into Rust core) |
| [`05_admin/bioconda/`](05_admin/bioconda/meta.yaml) | Ultra-lean Bioconda recipe (`blast >=2.12` + `skani >=0.3` runtime only; zero R runtime dependency) |
| [`05_admin/test_metacentrum_pbs.sh`](05_admin/test_metacentrum_pbs.sh) | End-to-end MetaCentrum PBS Pro (`-profile pbs_metacentrum`) & local smoke verifier for Nextflow DSL2 + `$SCRATCHDIR` caching |
| [`02_scripts/workflows/`](02_scripts/workflows/dddh_pipeline.nf) | Nextflow DSL2 pipeline (`local` and `pbs_metacentrum` profiles) |
| [`02_scripts/tests/`](02_scripts/tests/run_tests.sh) | Strict integration suite (`run_tests.sh --strict-env`), parameter sweep, 50-batch stress test, and `2 -> 128` genome scaling benchmark (`benchmark_genome_scaling.sh`) |
| [`03_docs/SPEC.md`](03_docs/SPEC.md) | Mathematical specification, trimming rules, cache layout, and QC guardrail definitions |
| [`03_docs/DECISIONS.md`](03_docs/DECISIONS.md) | Architectural decision register and empirical trade-off ledger |
| [`05_admin/verify_and_push.sh`](05_admin/verify_and_push.sh) | Fail-closed 6-gate release & push verifier (see [`05_admin/README_RELEASE_GATE.md`](05_admin/README_RELEASE_GATE.md)) |
