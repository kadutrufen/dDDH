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
- **Status:** Ratified — Validated on `n = 56` Real GGDC 3.0 Panel (`--preset ggdc3`, `btop_query_only`)
- **Decision:** Expose `--preset ggdc3` (default in `dddh` CLI & `dddh_pipeline.nf`) alongside `--preset legacy-w11` and `--engine nucmer`:
  - **`--preset ggdc3` (Production Default):** Whole-genome reciprocal `blastn` (`-task blastn --word-size 38 --hsp-len-metric aln_len --trim-mode btop_query_only --dust no --soft-masking false`), coupled optionally with `skani` 2D `(ANI, AF)` prefiltering (`--prefilter-ani`, `--prefilter-af`). `--trim-mode btop_exact` remains explicitly selectable for strict dual-interval boundedness.
  - **`--preset legacy-w11` (Reference / Diagnostic):** Whole-genome reciprocal `blastn` (`word_size=11`, `--hsp-len-metric mean_span`, `--trim-mode btop_exact`).
  - **`--engine nucmer` (Experimental Modular Engine):** `nucmer --maxmatch` (`MUMmer4` `.delta` exact match/indel parser with `interval_proportional` trimming).
- **Empirical Evidence (48-Pair Internal Parity vs. `word_size=11`, 59 Genomes):**
  - `baseline` (`word_size=11`): `770,607 ms` (`12m 51s`, `1.00x`), summed align `8,696,925 ms`.
  - `word_size_28`: `50,608 ms` (`15.23x` speedup), all-48 mean $|\Delta d_4| = 0.02774$, S2 ($n=6$) mean $|\Delta d_4| = 0.00366$ (max `0.01150`).
  - `word_size_38`: `29,917 ms` (`25.76x` speedup), all-48 mean $|\Delta d_4| = 0.03562$ (`mean_abs_delta_d0 = 0.06146`), S2 ($n=6$) mean $|\Delta d_4| = 0.00444$ (max `0.01418`).
  - `word_size_46`: `25,707 ms` (`29.98x` speedup), all-48 mean $|\Delta d_4| = 0.03801$ (`mean_abs_delta_d0 = 0.08362`), S2 ($n=6$) mean $|\Delta d_4| = 0.00483$ (max `0.01551`).
  - `engine_nucmer` (`--maxmatch`): `91,402 ms` (`8.43x` speedup), all-48 mean $|\Delta d_4| = 0.05556$ (`mean_abs_delta_d0 = 0.08799`), S2 ($n=6$) mean $|\Delta d_4| = 0.00711$ (max `0.01827`).
- **Empirical Evidence (`n = 56` Real GGDC 3.0 Stage A & B Benchmark, `02_scripts/tests/run_ggdc_n56_validation.sh`):**

| Profile (`dddh-core batch --jobs 18 --bootstrap 100`) | $d_4$ Pearson $r$ | $d_4$ MAE | $d_4$ max $|\Delta|$ | $d_0$ MAE | $d_6$ MAE | LOO-CV F2 dDDH MAE | Wall Time (ms) | Pareto ($d_4$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **`w38_btop_query_only_aln_len_dust_no` (`--preset ggdc3`)** | **`0.999992`** | **`0.000355`** | **`0.001137`** | **`0.003693`** | **`0.003112`** | **`0.0596%`** | **`57,349`** | **`TRUE`** |
| `w38_btop_exact_aln_len_dust_soft` | `0.999971` | `0.000496` | `0.001679` | `0.004753` | `0.004348` | `0.2417%` | `49,830` | `TRUE` |
| `w38_btop_exact_aln_len_dust_no` | `0.999970` | `0.000499` | `0.001628` | `0.004535` | `0.004153` | `0.2377%` | `47,791` | `TRUE` |
| `w46_btop_exact_aln_len_dust_no` | `0.996847` | `0.002166` | `0.032496` | `0.022973` | `0.019352` | `0.9941%` | `45,629` | `TRUE` |
| `w28_btop_exact_aln_len_dust_no` | `0.987552` | `0.003441` | `0.067805` | `0.018105` | `0.014527` | `0.9538%` | `97,412` | `FALSE` |
| `w38_btop_query_only_mean_dust_soft` | `0.999134` | `0.003970` | `0.010045` | `0.000149` | `0.002783` | `0.6135%` | `56,891` | `FALSE` |
| `w38_btop_exact_mean_dust_no` | `0.998989` | `0.004375` | `0.009949` | `0.007359` | `0.004153` | `0.7465%` | `55,772` | `FALSE` |
| `engine_nucmer` (`interval_proportional`) | `0.990112` | `0.012376` | `0.046101` | `0.028267` | `0.018086` | `2.0633%` | `211,985` | `FALSE` |

  - **Key Finding & Bioconda Decision:** All three `word_size=38` + `aln_len` profiles dominate the Pareto frontier and pass every `DEC-007` threshold. Switching `--preset ggdc3` to `w38_btop_query_only_aln_len_dust_no` improves Formula 2 accuracy **4x** (cutting LOO-CV dDDH% MAE from `0.2377%` to `0.0596%`, `d4` MAE `0.000355`, max error `0.001137`) because GGDC 3.0 applies query-only greedy trimming within each directional pass, while keeping `--trim-mode btop_exact` explicitly selectable for dual-interval boundedness. Additionally, embedding `ggdc3_calibrated_n56.json` natively in pure-`std` Rust (`dddh-core --calibrate`) eliminates all R runtime dependencies from core execution and the Bioconda `dddh` package (`run`: `blast >=2.12`, `skani >=0.3` only; matches R `calibrate_dddh.R` across all 56 pairs within `0.000100%`).

## DEC-004: Statistical Calibration & 95% Confidence Interval Scope
- **Status:** Validated — Bundled `GGDC3_VALIDATED_N56` Model Embedded in Rust Core & Exported to [`02_scripts/R/models/ggdc3_calibrated_n56.{rds,json}`]
- **Architecture:**
  1. **Point Estimates (`--transform log`):** Quasi-binomial GLMs `logit(dDDH/100) = beta_0 + beta_1 * log(pmax(d, 1e-6))` trained over interior distances $d \in (0, 1)$, paired with exact physical boundaries ($d \le 0 \implies 100\%$, $d \ge 1 \implies 0\%$). Across `n = 56`, `log(d)` reduces LOO-CV MAE by **22x–130x** over linear `logit ~ d` (F1: `0.1792%` vs `4.0745%`; F2: `0.0596%` vs `7.7350%`; F3: `0.1608%` vs `4.2600%`).
  2. **GGDC-Matched Model C.I. Envelope:** Standard regression `se.fit` reflects only curve-fitting uncertainty (~±0.05%), underestimating GGDC 3.0's wet-lab Model C.I. (`0.5%–5.8%`). `calibrate_dddh.R` fits an empirical quadratic logit-variance envelope per formula ($\sigma_\eta(d) = \sqrt{\max(v_0 + v_1 \log d + v_2 (\log d)^2, 10^{-8})}$ on $\text{half\_width}_\text{obs}^2$ in logit space) and emits `dddh_f{1,2,3}_ci_low/high`, reproducing GGDC 3.0's `Model C.I.` within `< 0.2%` MAE (`f2` in-sample `ci_low` MAE `0.1307%` / `ci_high` `0.1465%`; LOO-CV `0.1364%` / `0.1525%`; `f1` `0.1834%`/`0.1828%`; `f3` `0.1562%`/`0.1573%`).
  3. **`Prob(DDH >= 70%)` & Borderline Flag:** Separate linear-distance quasi-binomial GLMs `logit(P/100) ~ d` predict `prob_dddh_ge_70_f{1,2,3}` (LOO-CV MAE `0.0806%` on F2, `0.3515%` F1, `0.2457%` F3), alongside `borderline_70_flag = (dddh_f2_ci_low < 70.0) & (dddh_f2_ci_high >= 70.0)`.
- **Bundled `GGDC3_VALIDATED_N56` Model Parameters (`w38_btop_query_only_aln_len_dust_no`, `n = 56`, spanning `d4 = [0.0011, 0.1708]`, F2 dDDH `25.4%–99.4%`):**
  - **Formula 1 (`d0 -> ggdc_dddh_f1`):** `beta_0 = -1.9750`, `beta_1 = -1.6511`, envelope `(v0=0.0709, v1=0.0930, v2=0.0416)`, LOO-CV MAE `0.1792%` (RMSE `0.2153%`, 95% LoA `[-0.4264%, +0.4250%]`).
  - **Formula 2 (`d4 -> ggdc_dddh_f2`):** `beta_0 = -3.2609`, `beta_1 = -1.2397`, envelope `(v0=0.0582, v1=0.0423, v2=0.0095)`, LOO-CV MAE `0.0596%` (RMSE `0.0838%`, 95% LoA `[-0.1656%, +0.1658%]`, in-sample MAE `0.0575%`).
  - **Formula 3 (`d6 -> ggdc_dddh_f3`):** `beta_0 = -1.9277`, `beta_1 = -1.8547`, envelope `(v0=0.0481, v1=0.0695, v2=0.0364)`, LOO-CV MAE `0.1608%` (RMSE `0.1898%`, 95% LoA `[-0.3758%, +0.3749%]`).
  - **`Prob(DDH >= 70%)` F2 (`d4` linear):** `beta_0 = 4.0623`, `beta_1 = -76.4168`, in-sample MAE `0.0762%`, LOO-CV MAE `0.0806%`.
  - **Native Rust Zero-R Parity (`src/calibration.rs`):** Embedded via `include_str!("../assets/ggdc3_calibrated_n56.json")` (full IEEE-754 double export `digits = NA`); verified across all 56 pairs at **`0.000100%` max diff** and `0` flag mismatches vs `calibrate_dddh.R`.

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

## DEC-007: Validation Sign-Off Thresholds & `n = 56` Scorecard
- **Status:** Passed — Milestone 2 Validated (`GGDC3_VALIDATED_N56`, `all_passed = TRUE`)
- **Measured `w38_btop_query_only_aln_len_dust_no` (`--preset ggdc3`) vs. GGDC 3.0 (`n = 56` Real Pairs, `25.4%–99.4%` F2 dDDH):**
  - Distance $d_4$ agreement: Pearson $r = 0.999992$ (gate $\ge 0.999$), $\text{MAE} = 0.000355$ (gate $\le 0.002$), $\text{RMSE} = 0.0005$, $\max|\Delta d_4| = 0.001137$ — **PASS**.
  - Prediction dDDH% (Formula 2): LOO-CV $\text{MAE} = 0.0596\%$ / in-sample `0.0575%` (LOO-CV RMSE `0.0838%`; gate $\le 1.0\%$), LOO-CV 95% Bland-Altman LoA `[-0.1656%, +0.1658%]` / in-sample `[-0.1604%, +0.1604%]` (gate within $\pm 2.5\%$) — **PASS**.
  - Species (70%) boundary concordance: **`100.00%` (`55/55`)** outside the `[65%, 75%]` grey zone and **`100.00%` (`56/56`, $\kappa = 1.0000$)** overall across both in-sample and LOO-CV (gate $\ge 98\%$) — **PASS**.
  - Subspecies (79%) boundary concordance: **`100.00%` (`56/56`, $\kappa = 1.0000$)** on both in-sample and LOO-CV (gate $\ge 98\%$) — **PASS**.
  - Model C.I. envelope: `f2` `ci_low` MAE `0.1307%` in-sample / `0.1364%` LOO-CV; `ci_high` MAE `0.1465%` in-sample / `0.1525%` LOO-CV (`100.00%` coverage of GGDC 3.0 point estimates; both $< 0.5\%$) — **PASS**.
  - Stage C `skani` 2D `(ANI, AF)` prefilter: **0 false negatives** (`100.00%` recall) across all **36** reliable (`mean_cov >= 0.05`) GGDC `dDDH > 50%` pairs from `(ANI=75%, AF=0%)` through `(ANI=85%, AF=20%)`; setting `--prefilter-af >= 5%` cleanly isolates the single `1.55%`-coverage mobile-element artifact (`GCA_003243975.1` vs `GCA_003244105.1`, `d0 = 0.9849`, flagged `LOW_COVERAGE_D4_UNRELIABLE;SKANI_HIGH_ANI_LOW_AF`).
- **Bioconda Packaging Note:** Verified `mamba search --override-channels -c bioconda -c conda-forge dddh` (`PKG_NAME="dddh"` unclaimed) and isolated zero-R `$PREFIX` installation via `05_admin/bioconda/build.sh` (`blast >=2.12`, `skani >=0.3` runtime only).
