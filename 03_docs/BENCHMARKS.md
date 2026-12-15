# Validation Records, Benchmarks, & Extended Usage (`dDDH`)

Complete empirical validation tables, scaling benchmarks, architecture overview, and extended CLI usage moved out of the landing [`README.md`](../README.md). Mathematical formulations are documented in [`SPEC.md`](SPEC.md), and acceptance thresholds are logged in [`DECISIONS.md`](DECISIONS.md) (`DEC-007`).

---

## 1. Scientific Scope, Architecture, & Milestones

- **True Whole-Genome GBDP (Not ANIb):** Computes intergenomic Genome BLAST Distance Phylogeny distances ($d_0$, $d_4$ [Formula 2], $d_6$) and $|\Delta\text{G+C}|$ from reciprocal alignments of full canonical contigs resolved via **greedy-with-trimming** overlap exclusion (Henz et al. 2005; Auch et al. 2010a; Meier-Kolthoff et al. 2013). Genomes are never shredded into fixed 1,000–1,020 bp sliding windows.
- **Milestone 1 / 1.5 (Complete):** Deterministic canonical FASTA SHA-256 hashing (`genome_sha256`), symmetric unordered pair primitive (`pair_id`), reciprocal `blastn` and `nucmer --maxmatch` engines, exact `BTOP` greedy-with-trimming, biological QC flags (`qc_flags`), 2D `skani` `(ANI, AF)` prefiltering, pure-Rust `SplitMix64` HSP bootstrapping (`--bootstrap`), unified `dddh` CLI wrapper, SQLite + Apache Parquet caching, FastME trees, and 50-batch Nextflow concurrency.
- **Milestone 2 (Complete — `n = 56` Calibration + `n = 35` External Holdout):** Default `--preset ggdc3` (`--word-size 38 --hsp-len-metric aln_len --trim-mode btop_query_only --dust no --soft-masking false`) with native pure-Rust calibration (`GGDC3_VALIDATED_N56`, embedded JSON matching [`ggdc3_calibrated_n56.rds`](../02_scripts/R/models/ggdc3_calibrated_n56.rds) to `0.000100%` max diff) passes every `DEC-007` gate both in-sample/LOO-CV (`n = 56`) and strictly out-of-sample with zero refitting (`n = 35`).

```text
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

Verified design invariants (enforced across 29 Rust unit tests and 12 strict-environment integration stages in [`run_tests.sh`](../02_scripts/tests/run_tests.sh)):
- **Input-order symmetry & canonical invariance:** Sorting by `genome_sha256` guarantees bit-for-bit identical `d0`, `d4`, `d6`, and `pair_id`-seeded bootstrap intervals for `(A, B)` vs. `(B, A)`, plus contig-order, header, and line-wrapping invariance (`d(X, reorder(X)) == 0.0`).
- **Flag, never distort raw distances:** Biological diagnostics (`LOW_COVERAGE_D4_UNRELIABLE`, `SKANI_HIGH_ANI_LOW_AF`, `DELTA_GC_GT_1PCT`, `SIZE_ASYMMETRY_GT_2X`) populate `qc_flags` without altering raw distances. By default, `cluster_and_tree.R` masks `mean_cov < 0.05` entries to `1.0` inside tree/clustering matrices (`--low-cov-d4-action mask_to_one`).
- **Concurrent safety:** Per-genome BLASTDBs (`blastdb/<genome_sha256>/.ready`) and pair JSON caches commit atomically via temp-directory rename; `cache_store.R` uses SQLite WAL + `ON CONFLICT` logic that never overwrites verified `OK` rows with `PREFILTERED_*` entries.

---

## 2. Independent External Out-of-Sample Holdout (`n = 35`, Zero Refitting)

Frozen `GGDC3_VALIDATED_N56` native Rust predictions evaluated strictly out-of-sample (`refit_performed = FALSE`, `0` overlap with `milestone2_n56_manifest.tsv` by stem or normalized isolate key, `0` QC warning flags) across **35** unseen pairs spanning **40** unique genomes, **5** GGDC 3.0 star hubs, **4** genera, GC **`30.88%–71.47%`**, ANI **`81.76%–99.99%`**, and official GGDC 3.0 Formula 2 dDDH **`22.6%–99.9%`**.

Tracked pre-registered files:
- Manifest: [`01_data/ggdc_benchmark/holdout_external_manifest.tsv`](../01_data/ggdc_benchmark/holdout_external_manifest.tsv)
- Frozen local predictions: [`01_data/ggdc_benchmark/holdout_external_local_predictions.tsv`](../01_data/ggdc_benchmark/holdout_external_local_predictions.tsv)
- Official ingested GGDC 3.0 ground truth: [`01_data/ggdc_benchmark/holdout_external_ggdc_filled.tsv`](../01_data/ggdc_benchmark/holdout_external_ggdc_filled.tsv)

### 2.1 Overall Agreement (`n = 35`)

| Metric | Pearson `r` | MAE | RMSE | Max Err | Bias | 95% Bland–Altman LoA |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `d0` (Formula 1 dist.) | `0.999952` | `0.004469` | `0.005145` | `0.012330` | `-0.004469` | `[-0.009538, +0.000600]` |
| **`d4` (Formula 2 dist.)** | **`0.999989`** | **`0.000485`** | **`0.000649`** | **`0.001482`** | **`+0.000476`** | **`[-0.000402, +0.001354]`** |
| `d6` (Formula 3 dist.) | `0.999974` | `0.003695` | `0.004172` | `0.009589` | `-0.003695` | `[-0.007546, +0.000156]` |
| `dddh_f1_pct` (F1) | `0.999981` | `0.0972 pp` | `0.1274 pp` | `0.2771 pp` | `-0.0533 pp` | `[-0.2834, +0.1769] pp` |
| **`dddh_f2_pct` (F2 primary)** | **`0.999995`** | **`0.0628 pp`** | **`0.0746 pp`** | **`0.2002 pp`** | **`+0.0109 pp`** | **`[-0.1360, +0.1577] pp`** |
| `dddh_f3_pct` (F3) | `0.999988` | `0.0814 pp` | `0.1001 pp` | `0.2094 pp` | `-0.0204 pp` | `[-0.2153, +0.1746] pp` |
| `Prob(DDH >= 70%)` (F2) | `0.999998` | `0.0532 pp` | `0.0904 pp` | `0.3324 pp` | `+0.0392 pp` | `[-0.1227, +0.2011] pp` |

- **Model C.I. (F2):** `ci_low` MAE **`0.1331 pp`**, `ci_high` MAE **`0.2106 pp`**, mean width `5.107 pp` vs. GGDC `5.086 pp`, empirical coverage **`100.0%` (`35/35`)**.
- **Taxonomic concordance (F2):** 70% species **`100.00%`** (`35/35`, $\kappa = 1.0000$, TP=12, TN=23, FP=0, FN=0; `29/29` non-grey `[<67%, >73%]`); 79% subspecies **`100.00%`** (`35/35`, $\kappa = 1.0000$, TP=2, TN=33, FP=0, FN=0).

### 2.2 Species-Boundary Subset (`60% <= GGDC F2 <= 80%`, `n = 11`, Spanning `67.3%–76.9%`)

| Metric | Pearson `r` | MAE | RMSE | Max Err | Bias | 95% Bland–Altman LoA |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `d0` (Formula 1 dist.) | `0.999845` | `0.002677` | `0.002719` | `0.003187` | `-0.002677` | `[-0.003655, -0.001700]` |
| **`d4` (Formula 2 dist.)** | **`0.999906`** | **`0.000197`** | **`0.000207`** | **`0.000378`** | **`+0.000197`** | **`[+0.000064, +0.000330]`** |
| `d6` (Formula 3 dist.) | `0.999857` | `0.002453` | `0.002493` | `0.002955` | `-0.002453` | `[-0.003371, -0.001535]` |
| `dddh_f1_pct` (F1) | `0.999768` | `0.0661 pp` | `0.0937 pp` | `0.2166 pp` | `-0.0604 pp` | `[-0.2077, +0.0869] pp` |
| **`dddh_f2_pct` (F2 primary)** | **`0.999955`** | **`0.0535 pp`** | **`0.0611 pp`** | **`0.1093 pp`** | **`+0.0445 pp`** | **`[-0.0417, +0.1306] pp`** |
| `dddh_f3_pct` (F3) | `0.999842` | `0.0570 pp` | `0.0696 pp` | `0.1354 pp` | `-0.0158 pp` | `[-0.1552, +0.1236] pp` |
| `Prob(DDH >= 70%)` (F2) | `0.999953` | `0.0776 pp` | `0.0885 pp` | `0.1623 pp` | `+0.0411 pp` | `[-0.1200, +0.2022] pp` |

- **Boundary F2 C.I. & concordance:** `ci_low` MAE **`0.1573 pp`**, `ci_high` MAE **`0.2221 pp`**, mean width `6.188 pp` vs. GGDC `5.809 pp`, empirical coverage **`100.0%` (`11/11`)**; 70% concordance **`11/11` (`100.00%`; `5/5` non-grey)**; 79% concordance **`11/11` (`100.00%`)**.

### 2.3 Per-Genus Holdout Breakdown (`n = 35`)

| Genus | `n` | GC Range | GGDC F2 Range | `d4` MAE | `d4` Max Err | F2 MAE (pp) | F2 Max Err (pp) | F2 Bias (pp) | C.I. Cov. | 70% | 79% |
| :--- | ---: | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Streptomyces* | 17 | `69.89–71.47%` | `27.9–99.9%` | `0.000382` | `0.001179` | `0.0558` | `0.1194` | `+0.0101` | `100.0%` | `17/17` | `17/17` |
| *Pseudarthrobacter* | 9 | `64.60–65.99%` | `22.6–72.6%` | `0.000601` | `0.001408` | `0.0688` | `0.1400` | `+0.0110` | `100.0%` | `9/9` | `9/9` |
| *Microbacterium* | 5 | `69.85–70.78%` | `28.0–44.5%` | `0.000216` | `0.000322` | `0.0742` | `0.2002` | `+0.0742` | `100.0%` | `5/5` | `5/5` |
| *Clostridium* | 4 | `30.88–31.34%` | `24.4–41.1%` | `0.000996` | `0.001482` | `0.0652` | `0.0842` | `-0.0652` | `100.0%` | `4/4` | `4/4` |

Representative boundary predictions: `P13533 <-> GCF_050156205.1` (`67.3%` GGDC vs. `67.38%` local), `P5369 <-> P12468` (`71.4%` vs. `71.46%`), `P13533 <-> UV294A` (`72.6%` vs. `72.64%`).

![Figure 1: GGDC 3.0 Formula 2 dDDH calibration parity, Bland-Altman residuals, and Stage A Pareto frontier across n = 56 calibration pairs and n = 35 zero-refit external holdout pairs](figures/ggdc_validation_figure.png)

*Figure 1. Official GGDC 3.0 Formula 2 dDDH% parity with Model C.I.s (Panel A), Bland-Altman residuals against the ±2.5 pp `DEC-007` acceptance envelope (Panel B), and Stage A wall-time versus $d_4$ MAE Pareto frontier across 8 aligner/trimming profiles (Panel C), overlaying the `n = 56` calibration cohort and `n = 35` strictly out-of-sample external holdout cohort (`n = 91` total pairs).*

---

## 3. Calibration Panel Validation (`n = 56`, Milestone 2)

Trained and cross-validated across 56 real GGDC 3.0 pairs (`25.4%–99.4%` Formula 2 dDDH; [`01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv`](../01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv), `--jobs 18 --bootstrap 100`).

### 3.1 Stage A Parameter Sweep & Pareto Comparison (`n = 56`)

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

- **Stage B (`GGDC3_VALIDATED_N56`, `logit(dDDH/100) ~ log(d)` + quadratic logit-variance C.I. envelope):** Formula 2 LOO-CV dDDH% MAE **`0.0596%`** (in-sample `0.0575%`, LOO-CV RMSE `0.0838%`, 95% LoA `[-0.1656%, +0.1658%]`, vs. linear `logit ~ d` LOO-CV MAE `7.7350%`), `100.00%` (`56/56` overall & `55/55` non-grey `[65%, 75%]`) species concordance, `100.00%` (`56/56`) subspecies concordance, Model C.I. LOO-CV MAE `0.1364%` (`ci_low`) / `0.1525%` (`ci_high`) (`0.1307%` / `0.1465%` in-sample, `100%` GGDC point coverage), and `Prob(DDH >= 70%)` LOO-CV MAE `0.0806%` (`0.1792%` / `0.1608%` LOO-CV MAE on F1/F3 dDDH%). Native Rust `dddh-core --calibrate` matches R `calibrate_dddh.R` across all 56 pairs to **`0.000100%` max diff** (`0` flag mismatches).
- **Stage C (`skani` 2D Prefilter Grid):** **0 false negatives (`100%` recall)** across all 36 reliable (`mean_cov >= 0.05`) `dDDH > 50%` pairs from `(ANI=75%, AF=0%)` through `(ANI=85%, AF=20%)`; `--prefilter-af >= 5%` safely excludes the 1.55%-coverage mobile-element artifact (`GCA_003243975.1` vs. `GCA_003244105.1`).

### 3.2 Stratified 48-Pair Engine Sensitivity, Bootstrap, & Concurrency

Evaluated across a clade-balanced **48-pair stratified real bacterial panel** (**59** unique assemblies spanning **14+** clades; `S1_subspecies_high_ani = 14`, `S2_species_boundary = 6`, `S3_intragenus_distinct = 21`, `S4_stress_artifact_distant = 7`) using `dddh-core batch --jobs 18 --threads-per-blast 1`:

| Engine / Parameter Profile | Wall Time (ms) | Wall Speedup vs. Baseline | Summed Align CPU (ms) | All-48 Mean $\|\Delta d_4\|$ | All-48 Mean $\|\Delta d_0\|$ | S2 ($n=6$) Mean $\|\Delta d_4\|$ | S2 ($n=6$) Max $\|\Delta d_4\|$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `baseline` (`blastn`, `word_size=11`, `btop_exact`) | 770,607 | 1.00x | 8,696,925 | 0.00000 | 0.00000 | 0.00000 | 0.00000 |
| `word_size_28` (`dust=no`, `btop_exact`) | 50,608 | 15.23x | 370,463 | 0.02774 | 0.04276 | 0.00366 | 0.01150 |
| `word_size_38` (`dust=no`, `btop_exact`) | 29,917 | 25.76x | 286,700 | 0.03562 | 0.06146 | 0.00444 | 0.01418 |
| `word_size_38_dust_soft` (`dust=20 64 1`) | 29,234 | 26.36x | 320,366 | 0.03563 | 0.06171 | 0.00445 | 0.01427 |
| `word_size_46` (`dust=no`, `btop_exact`) | 25,707 | 29.98x | 264,913 | 0.03801 | 0.08362 | 0.00483 | 0.01551 |
| `engine_nucmer` (`nucmer --maxmatch`, `interval_proportional`) | 91,402 | 8.43x | 1,220,656 | 0.05556 | 0.08799 | 0.00711 | 0.01827 |

- **Pure-Rust HSP bootstrapping (`--bootstrap 100`):** Added **6 ms** summed bootstrap CPU time across all 48 pairs (`30,358 ms` vs. `32,604 ms` wall clock with `--word-size 38`); `48/48` point estimates fell inside their 95% empirical intervals (`d4_boot_sd` median `0.000738`, max `0.064954`).
- **50-batch concurrent shared-cache stress test ([`stress_test_50_batches.sh`](../02_scripts/tests/stress_test_50_batches.sh)):** 50 overlapping 4-pair batches (**200** pair evaluations spanning **55** unique pairs from **12** genomes, `maxForks = 20`, `--word-size 38 --bootstrap 100`) finished in **22.402 s** wall clock (`527,048 KB` Nextflow Peak RSS), `44%` (`88/200`) cache-hit rate, **0** corrupted JSONs (`55/55` valid), **0** incomplete BLASTDB directories (`12/12` `.ready`), **0** leftover `.tmp.*` files, `0.0` spread across duplicate evaluations, and `50/50` SQLite run records synced cleanly.

---

## 4. All-vs-All Genome Scaling (`N = 2 -> 128`) & Bounded-RAM Comparison

Evaluated via [`02_scripts/tests/benchmark_genome_scaling.sh`](../02_scripts/tests/benchmark_genome_scaling.sh) across nested `2 -> 4 -> 8 -> 16 -> 32 -> 64 -> 128` ladders (`1` to `8,128` unordered pairs, `--preset ggdc3 --calibrate --ani --bootstrap 100 --jobs 18 --threads-per-blast 1 --no-cache`) with pure `std::thread::scope` parallel `makeblastdb` staging and Longest-Processing-Time-first (LPT) pair scheduling:
- ***Microbacterium* ladder (`~3.5 Mb`, mean `3.46 Mb` at `N = 128`, GC `69.2%`):** 128 unique `genome_sha256` assemblies from the 173 `.fna` cohort seeded with `microbacterium_fma12` (`8.23%` pass rate at `N = 128` under `--prefilter-ani 80.0 --prefilter-af 5.0`).
- ***Streptomyces* ladder (`~8.3–8.5 Mb` high-GC, mean `8.32 Mb` / GC `69.3%` at `N = 128`):** 180 clade candidates (`89` `.fasta` + `91` `.fa`) deduplicated to **106** distinct *Streptomyces* assemblies (`74` duplicate `.fa` re-exports removed); `N = 2..64` (`8.44–8.62 Mb`) are 100% *Streptomyces*, with slots `107..128` filled by the 6 largest remaining `>= 6 Mb` Actinobacteria (including `10.10 Mb` *Streptacidiphilus*) and 16 largest remaining `>= 6 Mb` genomes (`17.96%` pass rate at `N = 128` under `--prefilter-ani 85.0 --prefilter-af 5.0`).

### 4.1 Baseline 28-Point Scaling Matrix (`N = 2..128`, Pre-RAM Refactor)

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

- **Empirical power-law exponents ($T \propto N^\alpha$ over $N \ge 16$):**
  - `microbacterium_prefiltered`: $\alpha = 1.21$ ($R^2 = 0.927$); `microbacterium_unprefiltered`: $\alpha = 1.93$ ($R^2 = 1.000$) — **`7.55x`** baseline (`7.86x` post-streaming) prefilter speedup at $N = 128$ (`162.13 s` baseline / `155.58 s` streaming vs. `1,223.49 s`, at `8.23%` pass rate).
  - `streptomyces_prefiltered`: $\alpha = 1.74$ ($R^2 = 0.999$); `streptomyces_unprefiltered`: $\alpha = 1.91$ ($R^2 = 0.999$) — **`2.75x`** baseline (`2.72x` post-streaming) prefilter speedup at $N = 128$ (`1,437.45 s` baseline / `1,451.77 s` streaming vs. `3,954.98 s`, at `17.96%` pass rate).
- **Parallel `makeblastdb` staging speedup (`microbacterium_prefiltered`, `--no-cache`, `--jobs 1` vs. `18`):**
  - $N = 64$ (`57` staged genomes): `4,268 ms -> 285 ms` (**`14.98x`** staging speedup; `9.87x` total wall speedup `369.34 s -> 37.43 s`).
  - $N = 128$ (`117` staged genomes): `7,943 ms -> 510 ms` (**`15.57x`** staging speedup; `9.90x` total wall speedup `1,604.30 s -> 162.13 s`).

### 4.2 Zero-Retention Streaming FASTA QC & On-Demand Staging (Peak RSS Before vs. After)

Removing retained contig byte buffers from `GenomeQualityControl` and streaming canonical FASTAs on demand (`stage_canonical_fasta_from_source`) eliminates linear $O(N)$ parent RAM growth (`--jobs 18 --threads-per-blast 1 --no-cache`, verified identical `ok_pairs`):

| Track | $N$ | `ok_pairs` (Before / After) | Peak RSS Before (MB) | Peak RSS After (MB) | RSS Reduction | Wall Before (s) | Wall After (s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `microbacterium_prefiltered` | 64 | 148 / 148 | 485.51 | 161.93 | **-66.65%** (-323.58 MB) | 37.43 | 34.33 |
| `microbacterium_prefiltered` | 128 | 669 / 669 | 930.88 | 280.51 | **-69.87%** (-650.37 MB) | 162.13 | 155.58 |
| `streptomyces_prefiltered` | 64 | 423 / 423 | 1,138.41 | 811.70 | **-28.70%** (-326.71 MB) | 426.28 | 437.46 |
| `streptomyces_prefiltered` | 128 | 1,460 / 1,460 | 2,208.47 | 849.71 | **-61.53%** (-1,358.76 MB) | 1,437.45 | 1,451.77 |

![Figure 2: All-vs-all genome scaling from N = 2 to 128 across four tracks, pipeline phase shares, and pre- vs. post-refactor bounded Peak RSS](figures/genome_scaling_figure.png)

*Figure 2. All-vs-all wall-clock scaling from `N = 2` to `128` genomes across prefiltered and unprefiltered *Microbacterium* (`~3.5 Mb`) and *Streptomyces* (`~8.3 Mb`) ladders (Panel A), wall-equivalent pipeline phase breakdown showing <1.2% Rust overhead (Panel B), and single-process Peak RSS reduction after eliminating $O(N)$ contig retention (Panel C).*

### 4.2b Whole-Process-Tree Aggregate Peak RSS & 4-/8-Core Laptop Profiles

Measured via `02_scripts/tests/benchmark_process_tree_and_laptop.sh` (sampling `VmRSS` across `dddh-core` plus all active `blastn`/`makeblastdb`/`skani` child processes every 100 ms alongside `/usr/bin/time -v` single-process `ru_maxrss`, `--preset ggdc3 --calibrate --ani --bootstrap 100 --no-cache`):

| Profile | Cohort (Prefiltered) | $N$ | Jobs | Aligned / Total | Wall (s) | Single-Proc `ru_maxrss` (MB) | `dddh-core` Parent RSS (MB) | Children Sum RSS (MB) | Whole-Tree Peak RSS (MB) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Laptop 4-core | *Microbacterium* (~3.5 Mb) | 64 | 4 | 148 / 2,016 | 102.2 | 162.1 | 48.6 | 553.7 | **602.4** (0.59 GiB) |
| Laptop 8-core | *Microbacterium* (~3.5 Mb) | 64 | 8 | 148 / 2,016 | 57.9 | 162.2 | 79.2 | 1,047.3 | **1,126.4** (1.10 GiB) |
| Workstation 18-core | *Microbacterium* (~3.5 Mb) | 64 | 18 | 148 / 2,016 | 51.1 | 190.1 | 130.4 | 2,389.0 | **2,485.0** (2.43 GiB) |
| Workstation 18-core | *Microbacterium* (~3.5 Mb) | 128 | 18 | 669 / 8,128 | 192.7 | 278.8 | 168.2 | 2,216.5 | **2,372.6** (2.32 GiB) |
| Laptop 4-core | *Microbacterium* (~3.5 Mb) | 128 | 4 | 669 / 8,128 | 431.2 | 166.5 | 54.2 | 589.8 | **644.0** (0.63 GiB) |
| Workstation 18-core | *Streptomyces* (~8.3 Mb) | 64 | 18 | 423 / 2,016 | 542.7 | 811.9 | 370.3 | 5,999.5 | **6,348.1** (6.20 GiB) |

Whole-process-tree memory scales with `--jobs` (concurrent `blastn` child footprint) rather than cohort size $N$: doubling *Microbacterium* from `N = 64` to `N = 128` keeps 4-core laptop total tree RAM flat (`602.4 -> 644.0 MB`; 7.2 min wall time for 8,128 pairs) and 18-core workstation total tree RAM flat (`2,485.0 -> 2,372.6 MB`).

### 4.2c OGRI Baseline Comparison, Calibration Dependence Audit, & In-Silico Stress Tests

- **Calibration dependence & model audit (`02_scripts/R/audit_calibration_and_dependence.R`):** Across the `n = 56` calibration set (`54` unique genomes across `5` groups / `7` taxonomic lineages), leave-one-hub-out grouped CV MAE is **`0.0631 pp`** (`RMSE 0.0868 pp`) and leave-one-genus-out CV MAE is **`0.0838 pp`** (confirming negligible star-hub overfitting). Quasi-binomial dispersion is $\hat{\phi} = 5.0 \times 10^{-6}$, Beta regression MLE matches to `0.0002 pp` (`0.0630 pp` holdout), and natural cubic splines (`df = 3`) are slightly worse on grouped-hub CV (`0.0665 pp`). On `n = 35` holdout (`40` unique genomes; `27/35` pairs with both genomes unseen; `18/35` from 3 completely unseen genera), every star hub achieves Formula 2 MAE `<= 0.0742 pp` and `100%` 70% concordance (`91/91` combined Clopper–Pearson 95% CI: `96.03%–100%`). GGDC-calibrated Model C.I. widths (`4.78 pp` mean) are `4.78×` wider at median than within-pair HSP bootstrap 95% intervals (`1.79 pp` mean, `1.03 pp` median), distinguishing empirical wet-lab regression dispersion from alignment resampling variance.
- **Head-to-head OGRI baselines across all `n = 91` pairs (`02_scripts/R/benchmark_ogri_baselines.R`, 18 workers):** `dddh` completes all 91 pairs in **`102.6 s`** (`0.0628 pp` holdout MAE, `0.0535 pp` boundary MAE) vs. 1,020-bp shredded ANIb (`2,082.4 s` = `20.3×` slower; `0.5228 pp` holdout MAE on charitable `n = 55` reliable fit, `0.8952 pp` on full `n = 56`) and `skani` ANI (`0.98 s`; `1.3340 pp` holdout MAE on charitable `n = 55` fit, `1.4088 pp` boundary MAE). Standard `skani ANI >= 95%` and `>= 96%` thresholds both misclassify real *Pseudarthrobacter* boundary pair `P13533 vs. GCF_050156205.1` (`96.48%` `skani` ANI, `95.79%` ANIb vs. `67.3%` GGDC F2 and `67.38%` `dddh`). Dropping overlapping HSPs without trimming (`greedy_drop`) degrades `d0` MAE `27×` (`0.1002`) and Formula 2 LOO-CV MAE nearly `7×` (`0.4088 pp`).
- **In-silico draft fragmentation, incompleteness, contamination, & mobile-element stress tests (`02_scripts/R/run_insilico_stress_tests.R`):** Across 6 validated congeneric pairs × 8 perturbations (48 runs), Formula 2 stays within `0.222 pp` mean drift at 600 contigs (median N50 `7.0 kb`), `0.572 pp` mean drift at 40% base deletion (vs. `26.89 pp` Formula 1 and `25.50 pp` Formula 3), and `0.002 pp` max drift at 15% foreign bacterial DNA (`0/48` species flips). Spiking a shared 50 kb identical plasmid (~1.1%–1.2% coverage) into two unrelated cross-phylum pairs inflates unguarded Formula 2 to `100.0%` and `70.8%`, whereas `dddh` flags `2/2` with `LOW_COVERAGE_D4_UNRELIABLE` + `SKANI_HIGH_ANI_LOW_AF` and blocks `2/2` cleanly under `--prefilter-ani 80.0 --prefilter-af 5.0`.
- **91-pair / 895-genome 2D prefilter grid & FastME masking (`02_scripts/R/audit_prefilter_and_trees.R`):** `--prefilter-ani 80.0 --prefilter-af 5.0` retains `51/51` (`100%`, 95% CI `93.02%–100%`) reliable `>= 50%` GGDC pairs and `32/32` (`100%`, 95% CI `89.11%–100%`) `>= 70%` pairs while blocking `2,241/2,243` (`99.91%`) high-ANI/low-AF edges across `102,449` `skani` edges (out of `400,065` possible pairs). On 99 *Streptomyces* genomes, average-, single-, and complete-linkage clustering all yield `22` identical species clusters (`100%` Rand agreement), and the complete `42`-genome unprefiltered clique retains `nRF = 0.0000` (cophenetic $r = 1.0000$) inside the full masked FastME tree, while deep inter-clade branches across prefiltered pairs exhibit 19 negative edges and shift under fill sensitivity (`nRF = 0.0625` at `0.50`).

![Supplementary Figure S1: Head-to-head OGRI baselines, draft perturbation stability, and 50 kb mobile-element guardrail verification](figures/v3_robustness_and_baselines_figure.png)

---

## 4.3 Real Cohort Case Studies & 2D `skani` OGRI Guardrail Landscape

Applied to two full bacterial cohorts (`--preset ggdc3 --calibrate --ani --bootstrap 100 --jobs 18`):
- ***Microbacterium* (`n = 173`, `14,878` pairs):** `--prefilter-ani 80.0 --prefilter-af 5.0` skips `13,840/14,878` (`93.0%`) pairs and finishes in `239 s`. Closest calibrated hit to isolate `microbacterium_fma12` is *M. proteolyticum* CECT 8356 (`44.70%` local, Model C.I. `42.05%–47.38%`; `44.5%` official GGDC 3.0), confirming novel species status (`<70%`).
- ***Streptomyces* (`n = 99`, `4,851` pairs):** `--prefilter-ani 85.0 --prefilter-af 5.0` skips `3,560/4,851` (`73.4%`) pairs and resolves `22` calibrated 70% species clusters (`6` NCBI-anchored, `16` Antarctic isolate-only), flagging boundary pair `P5369 <-> P12468` in Cluster `C18` (`71.46%` local / `71.4%` GGDC 3.0, Model C.I. `[68.2%, 74.5%]` crossing `70%`).
- **895-genome OGRI guardrail landscape (`102,449` `skani` edges):** Detects `2,243` `SKANI_HIGH_ANI_LOW_AF` (`ANI >= 95%`, `min_af < 10%`) artifacts (`2,241` blocked by `--prefilter-af 5.0`), including `GCA_003243975.1 <-> GCA_003244105.1` (`100%` ANI, `1.0%` AF, `56.3%` GGDC F2 on `1.55%` coverage), while retaining `36/36` (`100%`, `0` FN) reliable `>50%` GGDC biological pairs.

![Figure 3: Microbacterium fma12 novel species screening, Antarctic Streptomyces 70% clustering, and 895-genome 2D skani OGRI artifact guardrail landscape](figures/cohort_case_studies_figure.png)

*Figure 3. Real cohort applications and OGRI artifact guardrails: top-15 ranked *Microbacterium* `fma12` hits with Model C.I.s (Panel A), 70% species cluster distribution across 99 *Streptomyces* assemblies highlighting boundary pair `P5369 <-> P12468` (Panel B), and 895-genome `(skani ANI, min AF)` prefilter guardrail landscape (Panel C).*

---

## 5. Extended CLI, Validation, & Figure Reproduction Commands

```bash
# Query one assembly against a folder with skani 2D prefiltering
dddh query --query isolate.fna --targets reference_dir/ --calibrate \
  --prefilter-ani 80.0 --prefilter-af 5.0 --jobs 8 --out results/query_hits.tsv

# All-vs-all with SQLite/Parquet sync and FastME tree + species clusters (d4 = 0.0364)
dddh all-vs-all --inputs clade_assemblies/ --include-self --ani --bootstrap 100 \
  --jobs 16 --calibrate --sync-sqlite 04_results/pair_cache.sqlite \
  --parquet-out results/clade_ava.parquet --build-tree --out results/clade_ava.tsv

# Pair-manifest batch execution
dddh batch --manifest-in pairs_manifest.tsv --jobs 16 --calibrate --bootstrap 100 \
  --sync-sqlite 04_results/pair_cache.sqlite --out results/batch_out.tsv

# MetaCentrum PBS Pro cluster smoke test (uses node-local $SCRATCHDIR cache)
bash 05_admin/test_metacentrum_pbs.sh --profile pbs_metacentrum

# Reproduce n = 56 calibration sweep and standalone Stage C + DEC-007 validation
bash 02_scripts/tests/run_ggdc_n56_validation.sh --jobs 18
Rscript 02_scripts/R/validate_benchmark.R \
  --local-tsv 04_results/ggdc_n56_validation/w38_btop_query_only_aln_len_dust_no_calibrated.tsv \
  --benchmark-tsv 01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv \
  --out-dir 04_results/ggdc_n56_validation/validation_report_btop_query_only_insample

# Reproduce n = 35 zero-refit external holdout scoring & Figure 1 (n = 56 + 35 = 91)
Rscript 02_scripts/R/evaluate_external_holdout.R --require-complete \
  --ggdc-csv-dir 04_results/ggdc_holdout_results \
  --manifest-in 01_data/ggdc_benchmark/holdout_external_manifest.tsv \
  --local-tsv 01_data/ggdc_benchmark/holdout_external_local_predictions.tsv \
  --out-dir 04_results/ggdc_holdout_evaluation
Rscript 02_scripts/R/plot_ggdc_validation.R \
  --holdout-pairs-tsv 04_results/ggdc_holdout_evaluation/holdout_pair_comparison.tsv

# Reproduce Figure 2 (N = 2..128 scaling + bounded-RAM overlay)
Rscript 02_scripts/R/plot_scaling_benchmark.R \
  --ram-comparison-tsv 04_results/benchmarks/ram_optimization_comparison.tsv

# Reproduce Figure 3 (Microbacterium/Streptomyces cohorts + 895-genome OGRI guardrails)
Rscript 02_scripts/R/plot_cohort_case_studies.R
```

- **Bioconda packaging & release procedure:** See [`05_admin/bioconda/meta.yaml`](../05_admin/bioconda/meta.yaml), [`05_admin/bioconda/build.sh`](../05_admin/bioconda/build.sh), and [`05_admin/bioconda/RELEASE_V0_1_0_CHECKLIST.md`](../05_admin/bioconda/RELEASE_V0_1_0_CHECKLIST.md).
- **Release gate verification:** See [`05_admin/verify_and_push.sh`](../05_admin/verify_and_push.sh) and [`05_admin/README_RELEASE_GATE.md`](../05_admin/README_RELEASE_GATE.md).
