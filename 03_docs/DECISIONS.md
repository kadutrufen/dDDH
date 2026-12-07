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
  - **Key Finding (`48`-Pair Internal Parity vs. `word_size=11`):** `blastn --word-size 38` is `3.05x` faster than `nucmer --maxmatch` while staying closer to the `word_size=11` reference across both S2 species-boundary pairs and overall $d_0$/$d_4$ distances.
- **Empirical Evidence (8 Real GGDC 3.0 Pairs — Stage A Micro-Sweep, `02_scripts/tests/run_ggdc_stage_a_microsweep.sh`):**
  - `w38_btop_exact_aln_len_dust_no` (`blastn --word-size 38 --hsp-len-metric aln_len --trim-mode btop_exact --dust no`, BLAST+ default `2/-3`): achieves near-exact Formula 2 parity against GGDC 3.0 with $d_4$ Pearson $r = 0.999990$, $\text{MAE} = 0.000198$, $\text{RMSE} = 0.000249$, $\max|\Delta d_4| = 0.000425$ ($d_0$ MAE `0.002474`, $d_6$ MAE `0.002180`).
  - `w38_btop_query_only_mean_dust_soft` (`--hsp-len-metric mean_span --trim-mode btop_query_only --dust "20 64 1" --soft-masking true`): achieves $d_0$ MAE `0.000055`, RMSE `0.000098`, Pearson $r = 1.000000$ ($d_4$ MAE `0.002545`).
  - Contrast on the same 8 real GGDC 3.0 pairs:
    - `w38_btop_exact_mean_dust_no` (`mean_span` at `word_size=38`): $d_4$ MAE `0.002727` ($\max = 0.004160$), confirming Formula 2 counts alignment columns (`aln_len`).
    - `w38_legacy_rew1_pen3_aln_len` (`--blast-arg -reward --blast-arg 1 --blast-arg -penalty --blast-arg -3`): $d_4$ MAE `0.018518` ($\max = 0.045799$), confirming GGDC 3.0 uses BLAST+ `2/-3` rather than legacy `blastall` `1/-3`.
    - `ref_word_size_46` ($d_4$ MAE `0.007942`), `ref_word_size_28` ($d_4$ MAE `0.008975`), `ref_engine_nucmer` ($d_4$ MAE `0.017121`), and `ref_baseline_w11` (`word_size=11`: $d_4$ MAE `0.029584`, Pearson $r = 0.415511$, $\max|\Delta d_4| = 0.211177$ on `GCA_003243975.1` vs `GCA_003244105.1`, where `word_size=38` reproduced GGDC 3.0's `d0=0.9849, d4=0.0585, d6=0.9858` cleanly).
  - **Action (`Pending 56-Pair Sign-Off`):** Keep CLI defaults explicit while recommending `--word-size 38 --hsp-len-metric aln_len` (`dust=no` for $d_4$/$d_6$) pending full `n=56` GGDC 3.0 validation.

## DEC-004: Statistical Calibration & 95% Confidence Interval Scope
- **Status:** Pilot Empirical Fit (`PILOT_FIT_N8_AWAITING_UPPER_RANGE`) & Bootstrapping Implemented (`TODO_CONFIRM_WITH_PI`)
- **Decision Needed:**
  1. Locate and verify published GLM parameters from Meier-Kolthoff et al. (2013, *BMC Bioinformatics* 14:60) and Meier-Kolthoff et al. (2022, *Nucl Acids Res* 50:W210–W215).
  2. Decide whether Milestone 2 production predictions rely on (a) verified literature GLM coefficients, (b) empirical `logit(dDDH/100) ~ log(d)` reverse-calibration against our expanding GGDC 3.0 benchmark (`evaluate_sweep_against_ggdc.R` + `calibrate_dddh.R`), or (c) dual reporting of both.
  3. Confirm 95% CI methodology: link-scale Wald/bootstrap intervals vs. GGDC-style empirical error bounds + pure-Rust trimmed-HSP pseudo-bootstrapping (`--bootstrap <N>`).
- **Empirical Evidence:**
  - **Pure-Rust HSP Bootstrapping (`--bootstrap 100`):** Deterministic `SplitMix64` resampling seeded by 256-bit `pair_id` added only **6 ms** summed CPU time across all 48 real pairs (`32,604 ms` vs `30,358 ms` wall clock with `--word-size 38`); `48/48` point estimates fell inside their 95% percentile CIs (`d4_boot_sd` median `0.000738`, max `0.064954`).
  - **Stage B 8-Pair GGDC 3.0 GLM Fit (`w38_btop_exact_aln_len_dust_no`, `calibrate_dddh.R --transform log`):**
    - Modeling `logit(dDDH/100) ~ log(d)` over interior distances $d \in (0, 1)$ with exact boundary physics ($d \le 0 \implies 100\%$, $d \ge 1 \implies 0\%$) achieves Formula 2 LOO-CV MAE `0.1066%` (`RMSE = 0.1463%`, in-sample MAE `0.0855%`, $\beta_0 = -3.2588, \beta_1 = -1.2366$) vs linear `logit ~ d` LOO-CV MAE `2.6884%` (`RMSE = 3.7020%`, in-sample `1.9995%`). Formula 1 LOO-CV MAE drops from `5.2793%` (linear) to `0.4485%` (log); Formula 3 drops from `5.0448%` (linear) to `0.3667%` (log).
    - `Prob(DDH >= 70%)` (`prob_dddh_ge_70_f2`) follows a linear-distance logit `logit(P/100) ~ d4` ($\beta_0 = 4.0785, \beta_1 = -77.1419$; in-sample MAE `0.2137%`, LOO-CV MAE `0.3610%`, RMSE `0.5346%`).
  - **Expanded 633-Genome Panel & Dense 4-Hub Upload Plan:** `skani triangle` across all `633` assemblies (`378` NCBI + `255` lab isolates) yielded `21,464` edges $\ge 70\%$ ANI. Using `02_scripts/R/select_dense_star_hubs.R`, `4` dense star hubs (`01_data/ggdc_benchmark/milestone2_dense_hubs_manifest.tsv`, `04_results/ggdc_upload_bundles_v2/`) cover `48` new unique pairs (`41` genomes) spanning the missing upper `75%–98%` dDDH regime (`S1_upper_75_98_dddh = 16`), `S2_species_boundary = 15`, and `S3_intragenus_distinct = 17` across ANI `[84.23%, 99.89%]` and AF min `[15.71%, 94.90%]`.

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
