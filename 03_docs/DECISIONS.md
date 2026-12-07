# Architecture & Scientific Decision Log — `dDDH_tool`

Use this register during PI / peer review to ratify engineering defaults and benchmark acceptance criteria.

---

## DEC-001: Honest Scientific Positioning
- **Status:** Adopted
- **Decision:** Position the tool strictly as a **GBDP Formula 2 ($d_4$)-based local dDDH estimator**, never claiming byte-for-byte equivalence with TYGS/GGDC 3.0 without empirical benchmark proof.
- **Rationale:** GGDC/TYGS uses proprietary/server-pinned BLAST+ versions, BLAST flags, and GLM calibration coefficients. Reporting raw distances ($d_0, d_4, d_6$) separately from statistical dDDH% calibration protects scientific transparency.

## DEC-002: Implementation Stack (Rust + R + Nextflow, No Python)
- **Status:** Adopted (Pending PI Sign-Off)
- **Options Considered:**
  1. **Rust `1.97.1` (pure `std` binary) + R `4.5.3` (`dddh` Conda/Mamba runtime) + Nextflow `26.10.7`** *(Selected)*
  2. `C++/Rcpp` + R + Nextflow
  3. Python + R + Nextflow
- **Rationale:** `rustc`/`cargo` (`1.97.1`) compiles a zero-dependency Rust binary offline in <1s, guarantees thread safety, and streams `blastn` stdout directly into greedy-with-trimming without temporary disk bloat. Inside the unified `dddh` Conda/Mamba environment (`05_admin/environment.yml`), `R 4.5.3` ships all required statistical and phylogenetics packages (`ape`, `arrow`, `DBI`, `RSQLite`, `data.table`, `ggplot2`, `optparse`, `jsonlite`, `testthat`).

## DEC-003: Fidelity vs. Speed Engine Tiers
- **Status:** Proposed — Empirical Benchmarks Populated (`TODO_CONFIRM_WITH_PI`)
- **Decision Needed:** Confirm which tiers we expose in production workflows:
  - **Tier 1 (Reference):** Whole-genome reciprocal `blastn` (`-task blastn`, default `word_size=11`) + greedy-with-trimming (`btop_exact`).
  - **Tier 2 (High-Throughput High-Fidelity `blastn` + `skani` 2D Prefilter):** `blastn --word-size 38` coupled with optional `skani` 2D `(ANI, AF)` prefiltering (`--prefilter-ani`, `--prefilter-af`) skipping unrelated genomes and mobile-element false highs (`SKANI_HIGH_ANI_LOW_AF`, e.g., `GCA_003243975.1` vs `GCA_003244105.1` at `100.00%` ANI on `1.00%` min AF).
  - **Tier 3 (Experimental Modular Engine):** `nucmer --maxmatch` (`MUMmer4` `.delta` exact match/indel parser with `interval_proportional` trimming).
- **Empirical Evidence (48-Pair Stratified Real Bacterial Panel, 59 Genomes):**
  - `baseline` (`word_size=11`): `770,607 ms` (`12m 51s`, `1.00x`), summed align `8,696,925 ms`.
  - `word_size_28`: `50,608 ms` (`15.23x` speedup), all-48 mean $|\Delta d_4| = 0.02774$, S2 ($n=6$) mean $|\Delta d_4| = 0.00366$ (max `0.01150`).
  - `word_size_38`: `29,917 ms` (`25.76x` speedup), all-48 mean $|\Delta d_4| = 0.03562$ (`mean_abs_delta_d0 = 0.06146`), S2 ($n=6$) mean $|\Delta d_4| = 0.00444$ (max `0.01418`).
  - `word_size_46`: `25,707 ms` (`29.98x` speedup), all-48 mean $|\Delta d_4| = 0.03801$ (`mean_abs_delta_d0 = 0.08362`), S2 ($n=6$) mean $|\Delta d_4| = 0.00483$ (max `0.01551`).
  - `engine_nucmer` (`--maxmatch`): `91,402 ms` (`8.43x` speedup), all-48 mean $|\Delta d_4| = 0.05556$ (`mean_abs_delta_d0 = 0.08799`), S2 ($n=6$) mean $|\Delta d_4| = 0.00711$ (max `0.01827`).
  - **Key Finding:** `blastn --word-size 38` is `3.05x` faster than `nucmer --maxmatch` while staying closer to the `word_size=11` reference across both S2 species-boundary pairs and overall $d_0$/$d_4$ distances. Keep `nucmer` strictly as an optional experimental backend (`--engine nucmer`) and prepare `--word-size 38` vs `28` for Milestone 2 GGDC 3.0 Pareto sign-off.

## DEC-004: Statistical Calibration & 95% Confidence Interval Scope
- **Status:** Open — Trimmed-HSP Bootstrapping Implemented (`TODO_VERIFY_FROM_LITERATURE` & `TODO_CONFIRM_WITH_PI`)
- **Decision Needed:**
  1. Locate and verify published GLM parameters from Meier-Kolthoff et al. (2013, *BMC Bioinformatics* 14:60) and Meier-Kolthoff et al. (2022, *Nucl Acids Res* 50:W210–W215).
  2. Decide whether Milestone 2 production predictions rely on (a) verified literature GLM coefficients, (b) empirical quasi-binomial / spline reverse-calibration against our 48-pair GGDC 3.0 benchmark (`evaluate_sweep_against_ggdc.R` + `calibrate_dddh.R`), or (c) dual reporting of both.
  3. Confirm 95% CI methodology: link-scale Wald/bootstrap intervals vs. GGDC-style empirical error bounds + pure-Rust trimmed-HSP pseudo-bootstrapping (`--bootstrap <N>`).
- **Empirical Evidence:**
  - **Pure-Rust HSP Bootstrapping (`--bootstrap 100`):** Deterministic `SplitMix64` resampling seeded by 256-bit `pair_id` added only **6 ms** summed CPU time across all 48 real pairs (`32,604 ms` vs `30,358 ms` wall clock with `--word-size 38`); `48/48` point estimates fell inside their 95% percentile CIs (`d4_boot_sd` median `0.000738`, max `0.064954`).
  - **ROI GGDC 3.0 Submission Plan:** Exact kernelized MVC decomposes all `48` pairs (`59` genomes) into `30` web jobs: `Jobs 1–4` cover `6/6` S2 species-boundary pairs (`12.50%`), `Top 8` cover `18/48` (`37.50%`), and `Top 10` cover `22/48` (`45.83%`).

## DEC-005: Operational Definition of "50 Concurrent Batches"
- **Status:** Verified Locally (`02_scripts/tests/stress_test_50_batches.sh`) (`TODO_CONFIRM_WITH_PI`)
- **Options:**
  - *Workstation default:* Nextflow `local` profile scheduling `50` queued `RUN_BATCH_CHUNK` tasks (`maxForks = 20`, `1` thread per worker, zero CPU oversubscription) against a single shared cache directory and SQLite WAL store.
  - *HPC (PBS / MetaCentrum):* Up to `50` simultaneous PBS array/Nextflow tasks (`maxForks = 50`, `cpus = 1` per task), with `M` pairs per batch chunk (suggested `M = 20–50` pairs/chunk to amortize scheduler overhead).
- **Empirical Evidence (50-Batch Shared-Cache Stress Test):**
  - Ran `50` concurrent batches × `4` pairs = `200` evaluations spanning `55` unique pairs from `12` assemblies (`--word-size 38 --bootstrap 100`, `maxForks = 20`).
  - Completed in **22.402 s** wall clock (`527,048 KB` Peak RSS) with `44%` (`88/200`) cache-hit rate across overlapping waves, `0` corrupted JSON cache files (`55/55` valid), `0` incomplete BLASTDB staging dirs (`12/12` `.ready`), `0` leftover `.tmp.*` entries, `0.0` spread across duplicate `d0`/`d4`/bootstrap rows, and `50/50` runs / `55/55` unique bootstrap rows synced cleanly to SQLite & Parquet.

## DEC-006: HPC / MetaCentrum Execution & Container Strategy
- **Status:** Proposed (`TODO_CONFIRM_WITH_PI`)
- **Notes:** Local environment uses Conda/Mamba (`apptainer` is not installed locally). MetaCentrum PBS jobs should stage BLAST DBs on `$SCRATCHDIR` (node-local NVMe) to prevent shared filesystem IOPS contention during 50-way concurrent `blastn` runs.
- **Decision Needed:** Confirm MetaCentrum queue name, walltime limits, and whether to publish an Apptainer `.sif` alongside `05_admin/environment.yml`.

## DEC-007: Validation Sign-Off Thresholds
- **Status:** Proposed (`TODO_CONFIRM_WITH_PI`)
- **Candidate Criteria:**
  - Distance $d_4$ agreement vs GGDC 3.0: Pearson $r \ge 0.999$, MAE $\le 0.002$.
  - Prediction dDDH% (Formula 2) agreement: MAE $\le 1.0$ percentage point, 95% Bland-Altman LoA within $\pm 2.5\%$.
  - Species (70%) and subspecies (79%) boundary concordance $\ge 98\%$ outside the `[65%, 75%]` CI-overlapping grey zone.
- **Decision Needed:** Ratify or tighten thresholds prior to Milestone 2 evaluation.
