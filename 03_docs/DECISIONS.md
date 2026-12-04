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
- **Status:** Proposed (`TODO_CONFIRM_WITH_PI`)
- **Decision Needed:** Confirm which tiers we expose in production workflows:
  - **Tier 1 (Reference):** Whole-genome reciprocal `blastn` (`-task blastn`) + greedy-with-trimming (`btop_exact`).
  - **Tier 2 (High-Throughput Exact-on-Close):** `skani` prefilter skipping `blastn` only for pairs safely below the empirical 0-FN gate (requiring 0 missed pairs with GGDC dDDH $> 50\%$).
  - **Tier 3 (Experimental Fast Approximations):** `nucmer` (MUMmer4) and `mmseqs2` evaluated purely as speed-vs-MAE Pareto alternatives.

## DEC-004: Statistical Calibration & 95% Confidence Interval Scope
- **Status:** Open (`TODO_VERIFY_FROM_LITERATURE` & `TODO_CONFIRM_WITH_PI`)
- **Decision Needed:**
  1. Locate and verify published GLM parameters from Meier-Kolthoff et al. (2013, *BMC Bioinformatics* 14:60) and Meier-Kolthoff et al. (2022, *Nucl Acids Res* 50:W210–W215).
  2. Decide whether Milestone 2 production predictions rely on (a) verified literature GLM coefficients, (b) empirical quasi-binomial / spline reverse-calibration against our 50-pair GGDC 3.0 benchmark, or (c) dual reporting of both.
  3. Confirm 95% CI methodology: link-scale Wald/bootstrap intervals vs. GGDC-style empirical error bounds.

## DEC-005: Operational Definition of "50 Concurrent Batches"
- **Status:** Proposed (`TODO_CONFIRM_WITH_PI`)
- **Options:**
  - *Workstation default:* Up to `20` parallel `dddh-core batch` / `pair` workers $\times$ `1` thread per `blastn` (`20` logical CPUs total, zero oversubscription), processing a 50-batch manifest queue.
  - *HPC (PBS / MetaCentrum):* Up to `50` simultaneous PBS array/Nextflow tasks (`maxForks = 50`, `cpus = 1` per task), with `M` pairs per batch chunk (suggested `M = 20–50` pairs/chunk to amortize scheduler overhead).
- **Decision Needed:** Confirm target genome/pair counts for the initial 50-batch stress test.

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
