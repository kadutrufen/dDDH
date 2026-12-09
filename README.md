# `dDDH` — Local GBDP Formula 2 ($d_4$)-Based dDDH Estimator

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

---

## Repository Layout & Release Verification

| Directory / File | Purpose |
| :--- | :--- |
| [`02_scripts/cli/dddh`](02_scripts/cli/dddh) | Unified `$PREFIX`-aware CLI wrapper orchestrating Rust core + native `--calibrate` + optional R helpers |
| [`02_scripts/core_rust/`](02_scripts/core_rust/Cargo.toml) | Pure-`std` Rust core (`blast_aligner`, `mummer_aligner`, `hsp_trimming`, `skani_prefilter`, `calibration`, `pair_cache`, `output_manifest`) + embedded `GGDC3_VALIDATED_N56` asset |
| [`02_scripts/R/`](02_scripts/R/) | Optional R scripts for SQLite/Parquet sync, GGDC submission bundling/ingestion/Pareto scoring, custom `.rds` GLM fit/predict, and FastME trees |
| [`02_scripts/R/models/ggdc3_calibrated_n56.rds`](02_scripts/R/models/ggdc3_calibrated_n56.rds) | Validated `n = 56` GGDC 3.0 log-distance GLM + Model C.I. variance envelope bundle (+ [`ggdc3_calibrated_n56.json`](02_scripts/R/models/ggdc3_calibrated_n56.json) embedded into Rust core) |
| [`05_admin/bioconda/`](05_admin/bioconda/meta.yaml) | Ultra-lean Bioconda recipe (`blast >=2.12` + `skani >=0.3` runtime only; zero R runtime dependency) |
| [`02_scripts/workflows/`](02_scripts/workflows/dddh_pipeline.nf) | Nextflow DSL2 pipeline (`local` and `pbs_metacentrum` profiles) |
| [`02_scripts/tests/`](02_scripts/tests/run_tests.sh) | Strict integration suite (`run_tests.sh --strict-env`), parameter sweep, and 50-batch stress test |
| [`03_docs/SPEC.md`](03_docs/SPEC.md) | Mathematical specification, trimming rules, cache layout, and QC guardrail definitions |
| [`03_docs/DECISIONS.md`](03_docs/DECISIONS.md) | Architectural decision register and empirical trade-off ledger |
| [`05_admin/verify_and_push.sh`](05_admin/verify_and_push.sh) | Fail-closed 6-gate release & push verifier (see [`05_admin/README_RELEASE_GATE.md`](05_admin/README_RELEASE_GATE.md)) |
