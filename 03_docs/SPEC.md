# Technical Specification — Local GBDP ($d_4$)-Based dDDH Estimator

## 1. Scientific Positioning & Scope

This software is a **transparent, local GBDP Formula 2 ($d_4$)-based digital DNA-DNA hybridization (dDDH) estimator** designed for reproducible high-throughput pairwise, query-vs-database, all-vs-all, and batch phylogenomic comparisons.

- **Honest Framing:** We do **not** claim byte-for-byte numerical equivalence with the GGDC 3.0 or TYGS web servers without empirical benchmark proof across a reference panel.
- **True GBDP vs. Window-Slicing (ANIb) Pitfall:** This tool **never** fragments genomes into 1,000 bp or 1,020 bp sliding windows (which produces ANIb, not GBDP). It performs reciprocal local alignments over whole contigs/genomes and resolves paralogous/repetitive High-Scoring Segment Pair (HSP) overlaps via GBDP **greedy-with-trimming**.
- **Two-Stage Validation Separation:**
  1. **Distance Agreement (Stage A):** Reproducing raw GBDP distances ($d_0$, $d_4$, $d_6$) and $\Delta\text{G+C}$ relative to GGDC 3.0.
  2. **Prediction Agreement (Stage B):** Statistical calibration from $d_0/d_4/d_6$ to dDDH% and 95% confidence intervals (CIs), plus 70% species and 79% subspecies boundary concordance.

---

## 2. Canonical Genome Normalization & Unordered Pair Primitive

### 2.1 FASTA Validation & QC
- Input files may be plain-text FASTA (`.fa`, `.fna`, `.fasta`) or gzipped (`.gz`, streamed via `gzip -dc`).
- Validation fails fast (with contig header and 1-based line number) on:
  - empty files or zero contigs,
  - sequence lines occurring before any `>` header,
  - zero-length contigs,
  - invalid non-IUPAC nucleotide characters outside `ACGTRYKMSWBDHVN` (case-insensitive; rejects protein FASTAs or corrupt files). All 15 valid IUPAC nucleotide symbols are uppercased and preserved verbatim in canonical staged FASTAs passed to `makeblastdb`/`blastn`/`nucmer`.
- For each genome $X$:
  - `file_sha256`: SHA-256 of raw uncompressed input byte stream (provenance).
  - $\lambda_X = \text{total\_len}$: total count of valid IUPAC nucleotide bases across all contigs.
  - $\text{GC}_X = 100 \cdot \frac{G_X + C_X}{A_X + C_X + G_X + T_X}$ computed strictly over unambiguous `A,C,G,T` bases (excluding `N` and IUPAC ambiguity codes from both numerator and denominator).
  - Contig N50, longest contig length, contig count, unambiguous `acgt_len`, ambiguous `ambig_len`.

### 2.2 Canonical Genome Digest (`genome_sha256`) & Unordered Pair Primitive
To ensure biological identity is invariant to FASTA line-wrapping (e.g., 60 vs. 80 columns), contig header renaming, and contig ordering, while changing if even one base changes:
1. Uppercase each contig sequence (whitespace stripped) and compute `contig_sha256 = SHA256(seq_bytes)`.
2. Sort all contigs lexicographically by `(contig_sha256, original_index)` and assign deterministic canonical IDs `c000001`, `c000002`, ... when staging BLAST databases.
3. Compute:
   $$\text{hash}_X = \text{genome\_sha256}(X) = \text{SHA256}\Big(\big\|_{i=1}^{K_X} \text{sprintf}(\text{"\%d:\%s\textbackslash n"}, \text{len}_i, \text{contig\_sha256}_i)\Big)$$
4. Compute the **unordered canonical pair ID** shared by all four modes (`pair`, `query`, `all-vs-all`, `batch`):
   $$\text{pair\_id}(A, B) = \text{SHA256}\big(\min(\text{hash}_A, \text{hash}_B) \,\|\, \max(\text{hash}_A, \text{hash}_B)\big)$$
   where concatenation uses lowercase 64-char hex digests.
5. **Symmetric Execution Order:** Before staging or running directional alignments, order the genome pair canonically so $G_1$ has $\min(\text{hash}_A, \text{hash}_B)$ and $G_2$ has $\max(\text{hash}_A, \text{hash}_B)$, then execute $G_1 \to G_2$ and $G_2 \to G_1$. This guarantees **exact IEEE-754 bit-for-bit symmetry** $d_k(A,B) == d_k(B,A)$ regardless of caller argument order. (Reported per-genome coverage columns map back to the caller's `(query, ref)` orientation.)

---

## 3. Exact Mathematical Definitions (GBDP Distance Formulas)

Following Auch et al. (2010a, *Stand Genomic Sci* 2:117–134) and Meier-Kolthoff et al. (2013, *BMC Bioinformatics* 14:60):

Let $G_1$ and $G_2$ have total valid nucleotide lengths $\lambda_1$ and $\lambda_2$. Let reciprocal directional `blastn` + greedy-with-trimming yield:
- Direction $G_1 \to G_2$: trimmed HSP length sum $H_{12}$ and trimmed identical match sum $I_{12}$.
- Direction $G_2 \to G_1$: trimmed HSP length sum $H_{21}$ and trimmed identical match sum $I_{21}$.

The three linear GBDP distance formulas are:

1. **Formula 1 ($d_0$, genome-length-normalized HSP coverage distance):**
   $$d_0 = 1 - \frac{H_{12} + H_{21}}{\lambda_1 + \lambda_2}$$
   Sensitive to genome assembly completeness / shared gene content.

2. **Formula 2 ($d_4$, primary GGDC/TYGS formula — sequence-identity distance within HSPs):**
   $$d_4 = \begin{cases} 1 - \dfrac{I_{12} + I_{21}}{H_{12} + H_{21}} & \text{if } H_{12} + H_{21} > 0 \\ 1.0 & \text{if } H_{12} + H_{21} = 0 \end{cases}$$
   Independent of $\lambda_1, \lambda_2$, making $d_4$ robust to incomplete draft genomes.

3. **Formula 3 ($d_6$, genome-length-normalized identical bases distance):**
   $$d_6 = 1 - \frac{I_{12} + I_{21}}{\lambda_1 + \lambda_2}$$
   Combines sequence identity and shared genome content.

4. **$\Delta\text{G+C}$ content:**
   $$\Delta\text{G+C} = |\text{GC}_1 - \text{GC}_2|$$
   Used in GGDC/TYGS reporting as an auxiliary species-consistency check (e.g., flag $>1\%$ difference).

### 3.1 Boundedness Proof ($0 \le d_0, d_4, d_6 \le 1$)
In a directional run $X \to Y$, let accepted trimmed segments $s \in \mathcal{S}_{XY}$ satisfy **dual-interval disjointness** on both query $X$ (`q_span_s`) and subject $Y$ (`s_span_s`):
$$\sum_{s \in \mathcal{S}_{XY}} q\_\text{span}_s \le \lambda_X, \qquad \sum_{s \in \mathcal{S}_{XY}} s\_\text{span}_s \le \lambda_Y.$$
Defining segment length via symmetric mean span:
$$H_s = \frac{q\_\text{span}_s + s\_\text{span}_s}{2} \quad \implies \quad H_{12} = \sum_{s \in \mathcal{S}_{12}} H_s \le \frac{\lambda_1 + \lambda_2}{2}, \quad H_{21} \le \frac{\lambda_1 + \lambda_2}{2},$$
therefore $H_{12} + H_{21} \le \lambda_1 + \lambda_2$, guaranteeing $0 \le d_0 \le 1$. Since $0 \le I_s \le \min(q\_\text{span}_s, s\_\text{span}_s) \le H_s$, we simultaneously obtain $0 \le I_{12} + I_{21} \le H_{12} + H_{21} \le \lambda_1 + \lambda_2$, guaranteeing $0 \le d_4 \le 1$ and $0 \le d_6 \le 1$.

> **Note (`Milestone 2 n = 56 Validated`):** Across 56 real GGDC 3.0 pairs (`01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv`), GGDC 3.0 Formula 2 ($d_4$) defines HSP length $H_s$ using **alignment column count (`aln_len`)** and query-only reciprocal greedy trimming (`btop_query_only`): `--preset ggdc3` (`--word-size 38 --hsp-len-metric aln_len --trim-mode btop_query_only --dust no --soft-masking false`) achieves $d_4$ $r = 0.999992$, $\text{MAE} = 0.000355$ ($\max = 0.001137$), while `--trim-mode btop_exact` achieves $r = 0.999970$, $\text{MAE} = 0.000499$ with strict single-direction dual-interval bounds. Formula 1 ($d_0$) aligns closely with `btop_query_only` + `mean_span` + soft DUST masking ($d_0$ $\text{MAE} = 0.000149$). All three length metrics (`mean_span | query_span | aln_len`) and all five trim modes remain exposed explicitly.

---

## 4. Greedy-with-Trimming HSP Overlap Resolution

Raw local alignments contain overlapping HSPs caused by paralogous genes, multi-copy rRNA/IS repeats, and tandem duplications. Naive summation double-counts overlaps and can even push $H_{12} > \lambda_1$.

### 4.1 Priority Ordering (Per Directional Run)
Sort HSPs deterministically before sequential acceptance:
1. `bitscore` DESC (primary — avoids `evalue == 0.0` float underflow ties on HSPs > ~100–200 bp)
2. `evalue` ASC
3. `nident` DESC
4. `aln_len` DESC
5. Coordinate tie-breaker: `(qseqid, q_lo, sseqid, s_lo, s_rev)` ASC

> **`TODO_VERIFY_FROM_LITERATURE`:** Confirm exact GGDC tie-break order (`evalue` vs `bitscore` first; Auch et al. 2010a Methods; Meier-Kolthoff et al. 2013 Methods).

### 4.2 Dual-Interval Disjointness & Trimming Modes
GBDP literature (Henz et al. 2005; Auch et al. 2010a, *Stand Genomic Sci* 2:117–134; Meier-Kolthoff et al. 2013, *BMC Bioinformatics* 14:60) defines three HSP conflict-resolution families (`greedy`, `greedy-with-trimming`, and `coverage`). When overlaps occur on **either** query or subject coordinates (e.g., paralogous genes or multi-copy repeats), `greedy-with-trimming` trims overlapping sub-segments rather than discarding entire hits.

To allow exact empirical comparison against GGDC 3.0 in Milestone 2, five `TrimMode` implementations are decoupled behind the resolver interface:
1. **`btop_exact` (default — dual query + subject exclusion using BLAST `btop`):**
   Parses BLAST traceback operations (`btop` tokens: integer exact-match runs and `XY` mismatch/gap pairs) in alignment-column order alongside 1-based `(qpos, spos)` cursors. Columns whose `qpos` or `spos` (when non-gap) already lie inside `claimed_query` or `claimed_subject` are masked; maximal contiguous unclaimed runs (with terminal gap-only columns stripped) become trimmed segments with exact `nident`, `q_span`, `s_span`, and `aln_len`—zero proportional approximation error.
2. **`btop_query_only` (query-only exclusion using BLAST `btop`):**
   Enforces non-overlap strictly on `claimed_query` within each directional run (`X -> Y`), leaving subject-side repeat balancing to the reciprocal (`Y -> X`) pass. Exposed explicitly for Milestone 2 empirical testing against GGDC 3.0.
3. **`interval_proportional` (dual query + subject classical tabular fallback):**
   Subtracts `claimed_query` from `[q_lo, q_hi]` (handling splitting when a claimed interval lies strictly inside `[q_lo, q_hi]`), maps each surviving query sub-interval linearly to subject coordinates—explicitly inverting offset direction when `sstart > send` (minus strand)—then subtracts `claimed_subject` and maps back to query coordinates, scaling `nident` proportionally by surviving span ratio.
4. **`interval_query_only` (query-only classical tabular mode):**
   Subtracts `claimed_query` only, scaling `nident` proportionally.
5. **`greedy_drop` (ablation baseline):**
   Drops any HSP overlapping `claimed_query` or `claimed_subject` instead of trimming, for benchmarking against `greedy-with-trimming` (Meier-Kolthoff et al. 2013).

Claimed intervals from all surviving segments above `min_hsp_len` (default `1` bp) are inserted into `claimed_query` (and `claimed_subject` in dual modes).

---

## 5. Pinned BLAST+ Parameter Verification Checklist (Literature Audit Status)

Below is the audited mapping between published GBDP/GGDC SOP settings and `BLAST+`, separating **verified literature values** from **unpublished server-internal settings** (`TODO_VERIFY_EMPIRICALLY_ON_GGDC3`) to be swept on the 50-pair GGDC 3.0 panel in Milestone 2:

| Parameter / Flag | Current Prototype Default | Literature Verification Status | Reference & Provenance Notes |
| :--- | :--- | :--- | :--- |
| `-task` | `blastn` (NOT `megablast`) | **Verified (Literature)** | Auch et al. (2010b, *Stand Genomic Sci* 2:142–148, Table 1): legacy `blastall -p blastn` corresponds to `blastn -task blastn`. |
| `-evalue` | `10` | **Verified in SOP; variants tested** | Auch et al. (2010b) Table 1 uses `-e 10` (`-evalue 10`); Meier-Kolthoff et al. (2013, *BMC Bioinformatics* 14:60) also benchmarked no filtering and `1e-1` to `1e-8`. |
| `-max_target_seqs` | `100000` | **Verified (Literature)** | Auch et al. (2010b) Table 1 sets `-b 100000` (overriding default truncation for multi-contig genomes). |
| `-num_threads` | `1` per BLAST job | **Verified (Literature + Engineering)** | Auch et al. (2010b) Table 1 (`-a 1`); prevents CPU oversubscription across concurrent workers. |
| `-strand` | `both` (`blastn` default) | **Verified (Literature)** | Auch et al. (2010b) Table 1 (`-S 3`, both strands). |
| `-word_size` | `11` (`dddh-core` raw default); **`38`** (`--preset ggdc3` wrapper/Nextflow default) | **Validated on `n = 56` GGDC 3.0 Panel** | Meier-Kolthoff et al. (2013) identified `word_size = 38` for $d_4$; across `n = 56` real GGDC 3.0 pairs, `--word-size 38 --hsp-len-metric aln_len` achieved $d_4$ $r = 0.999970$ ($\text{MAE} = 0.000499$) under `btop_exact` and $r = 0.999992$ ($\text{MAE} = 0.000355$) under `btop_query_only`. |
| `-dust` / `-soft_masking` | `no` / `false` (configurable) | **Validated on `n = 56` GGDC 3.0 Panel** | `-dust no -soft_masking false` vs `-dust "20 64 1" -soft_masking true` both give $d_4$ MAE `~0.00050` at `word_size=38`; soft DUST + `btop_query_only` + `mean_span` matches Formula 1 ($d_0$ MAE `0.000149`). |
| `-reward` / `-penalty` / `--blast-arg` | `blastn` defaults (`2/-3/5/2/100`) | **Validated (`n = 8`/`56`): BLAST+ `2/-3`** | Overriding `-reward 1 -penalty -3` via repeatable `--blast-arg` degrades Formula 2 $d_4$ MAE to `0.018518`, confirming GGDC 3.0 runs BLAST+ `2/-3` defaults. Custom BLAST+ flags can be injected safely via `--blast-arg <token>` (included in `param_hash`). |
| `min_hsp_len` & tie-break | `1` bp; `bitscore` DESC then `evalue` ASC | **Validated (`n = 56`)** | Matches GGDC 3.0 $d_4$ within `0.001628` max error (`btop_exact`) / `0.001137` (`btop_query_only`) across all 56 pairs. |
| GLM calibration coefficients (dDDH%, Model C.I.s & `Prob. DDH >= 70%`) | Native pure-Rust `dddh-core --calibrate` (`src/calibration.rs` embedding `assets/ggdc3_calibrated_n56.json`) + `calibrate_dddh.R --transform log` (`02_scripts/R/models/ggdc3_calibrated_n56.{rds,json}`, status `GGDC3_VALIDATED_N56`) | **Validated (`n = 56`)** | `logit(dDDH/100) ~ log(d)` over $d \in (0, 1)$ with exact boundary physics ($d \le 0 \to 100\%$, $d \ge 1 \to 0\%$) achieves `0.0596%` LOO-CV MAE on Formula 2 vs `7.7350%` for linear `logit ~ d`; quadratic logit-variance Model C.I. envelope reproduces GGDC Model C.I. (`f2` LOO-CV `0.1364%` low / `0.1525%` high); linear `logit ~ d` predicts `prob_dddh_ge_70_f{1,2,3}` (`f2` LOO-CV MAE `0.0806%`). Native Rust `--calibrate` matches R `calibrate_dddh.R` within `0.000100%` max diff across all 56 pairs with zero R runtime dependency. |

---

## 6. Modular Interfaces & Content-Addressed Caching

```
FASTA QC + SHA256  ──▶  [Optional Prefilter: skani]
                                │
                                ▼
                    [Alignment Engine Trait]
             (blastn | experimental: nucmer, mmseqs2)
                                │ (stdout stream; no raw BLAST files on disk)
                                ▼
                  [Greedy-with-Trimming Resolver]
                  (btop_exact | interval | greedy)
                                │
                                ▼
                 [GBDP Distance Math: d0, d4, d6, ΔGC]
                                │
                                ▼
          [Lock-Free Pair Cache JSON + SQLite + Parquet]
                                │
                                ▼
                [R GLM Calibrator & Validation Suite]
```

- **Modular Aligner Backends (`--engine`):** Supports `--engine blastn` (default) and experimental `--engine nucmer` (`MUMmer4`, see Section 6.1). Each backend emits a distinct `param_hash` and uses isolated staging directories (`blastdb/` vs. `canonical_fasta/`) so cached results never collide.
- **Per-Genome DB Cache (`blastn`):** `04_results/cache/blastdb/<genome_sha256>/blastdb.*` built atomically (`tempdir` + `fs::rename`), shared safely across concurrent workers. `nucmer` stages only `04_results/cache/canonical_fasta/<genome_sha256>/genome.fna`.
- **Zero-Retention Streaming FASTA QC & On-Demand Staging (`fasta_parser.rs`, `skani_prefilter.rs`, `blast_aligner.rs`):** `parse_fasta_quality_control` hashes contigs line-by-line during initial QC and drops sequence vectors immediately, retaining zero nucleotide byte buffers in `GenomeQualityControl` (`count_retained_sequence_bytes() == 0`). When `skani` prefiltering or uncached BLAST/MUMmer staging requires canonical FASTAs, `stage_canonical_fasta_from_source` streams directly from `input_path`, verifies `genome_sha256` against the QC metadata, writes canonical `genome.fna`, and drops transient contig buffers before returning—eliminating $O(N)$ parent RAM growth (`-61.53%` Peak RSS on `N = 128` *Streptomyces*: `2,208.5 MB -> 849.7 MB`).
- **Parallel Atomic Genome Staging (`evaluate_pairs`, `ensure_staged_genome`, `ensure_staged_canonical_fasta`):** Before pair dispatch, unique uncached genomes are staged concurrently using a bounded `std::thread::scope` worker pool (`staging_workers = min(jobs, unique_uncached_genomes)`) coordinated via an `AtomicUsize` work-stealing cursor and `Mutex` result/error collection. Each worker constructs an isolated temp directory `.tmp.<hash12>.<pid>_<seq>` guaranteed strictly unique within the shared PID by a monotonic `AtomicU64` sequence counter (`TEMP_DIR_SEQUENCE`), commits atomically via `fs::rename`, and checks `.ready` + `genome.fna` markers if concurrent invocations race on identical `genome_sha256` keys.
- **Longest-Processing-Time-First (LPT) Pair Scheduling (`sort_task_queue_lpt`):** Prior to spawning the `std::thread::scope` alignment pool, uncached pair tasks are sorted descending by total nucleotide work `(len_first + len_second)`, breaking ties by `max(len_first, len_second)` DESC and then `pair_id` ASC. LPT dispatch eliminates large-genome tail stragglers across worker pools, while final TSV emission iterates over `pair_tasks` in exact caller input order so output row ordering remains strictly deterministic regardless of `--jobs` or LPT dispatch order.
- **Per-Pair Result Cache:** `04_results/cache/pairs/<pair_id[0..2]>/<pair_id>__<param_hash>.json`, where `param_hash = SHA256(canonical_engine_and_trim_params)`. Any parameter tweak invalidates only affected parameter keys. When `--bootstrap <N>` is requested (`N > 0`), cache entries with differing/absent bootstrap counts automatically trigger recomputation and atomic upgrade.
- **SQLite & Parquet Store:** `04_results/pair_cache.sqlite` (tables `genomes`, `pair_distances`, `runs` keyed on `(pair_id, param_hash)`) + optional Parquet export via `arrow`.

### 6.1 MUMmer4 (`nucmer`) Engine (`--engine nucmer`)
- Executes reciprocal `nucmer --maxmatch` (configured by `--threads-per-blast`, default `1`, inside an isolated per-invocation RAII temp directory via `--nucmer-bin` / `$NUCMER_BIN` / `PATH`) against canonicalized staged FASTAs (`c000001`, ...).
- Parses the native `<prefix>.delta` output directly in pure Rust (avoiding lossy `show-coords` `%IDY` rounding): for each alignment record with 1-based endpoints `(q_start, q_end, s_start, s_end)`, signed indel offsets determine exact alignment gap counts (`query_gaps` from negative offsets, `subject_gaps` from positive offsets), verifying `alignment_length = query_span + query_gaps == subject_span + subject_gaps` and exact matches `identical_count = alignment_length - total_errors`.
- Priority ranking uses `bit_score = max(0, 2 * identical_count - 3 * total_errors)`. Because `.delta` files do not contain base-level `BTOP` strings, `btop_exact` and `btop_query_only` map transparently to `interval_proportional` and `interval_query_only` (recorded in `trim_mode`, `param_hash`, and `run_manifest.json`).

### 6.2 Pure-Rust GBDP HSP Pseudo-Bootstrapping (`--bootstrap <N>`)
- Pools all accepted trimmed HSP segments `(segment_length, clamped_identities)` from both canonical directions (`G1 -> G2` followed by `G2 -> G1`) in deterministic order.
- Resamples `K = len(pooled)` segments with replacement `N` times using a pure-`std` `SplitMix64` PRNG seeded deterministically from the 256-bit `pair_id` SHA-256 digest (`seed = fold(word_0..word_3)`), ensuring bit-for-bit reproducibility and `(A, B) == (B, A)` input-order symmetry.
- Emits seven additional columns when `N > 0`: `d0_boot_low`, `d0_boot_high`, `d4_boot_low`, `d4_boot_high` (2.5% and 97.5% linear-interpolated Type-7 empirical percentiles), `d4_boot_sd` (sample standard deviation across replicates), and `d6_boot_low`, `d6_boot_high`. All seven columns persist to JSON cache, SQLite (`pair_distances`), and Parquet (`NA` on `PREFILTERED_*` rows).

### 6.3 Native Rust Empirical Calibration, Model C.I. Envelope, & Presets (`src/calibration.rs`, `calibrate_dddh.R`, `dddh`)
- **CLI & Nextflow Preset (`--preset ggdc3` vs `legacy-w11`):** Both `02_scripts/cli/dddh` and `02_scripts/workflows/dddh_pipeline.nf` default to `--preset ggdc3` (`--word-size 38 --hsp-len-metric aln_len --trim-mode btop_query_only --dust no --soft-masking false`), while allowing any explicit flag to override the preset.
- **Native Pure-Rust Calibration (`--calibrate`, `--calibrate-json <path>`):** `dddh-core` (`02_scripts/core_rust/src/calibration.rs`) embeds full IEEE-754 double weights (`digits = NA`) from `02_scripts/core_rust/assets/ggdc3_calibrated_n56.json` via `include_str!`, appending all 19 calibrated columns directly to `--out` with **zero R runtime dependency** (and supporting custom exported JSON models via `--calibrate-json`, while `--calibrate-model <rds>` remains available via optional `calibrate_dddh.R`).
- **Log-Distance dDDH% GLM + Exact Boundaries:** For each formula $k \in \{1, 2, 3\}$ mapping distance $d \in \{d_0, d_4, d_6\}$, fits `glm(dddh/100 ~ log(max(d, 1e-6)), family = quasibinomial("logit"))` over interior training pairs $d \in (0, 1)$, enforcing exact boundaries $d \le 0 \implies 100\%$ and $d \ge 1 \implies 0\%$ at prediction time (`PREFILTERED_*` rows emit `NA` while preserving `qc_flags` and `calibration_status = status`).
- **GGDC-Matched Model C.I. Variance Envelope:** Rather than raw `se.fit` (which reflects only GLM regression uncertainty), `--mode fit` regresses observed GGDC 3.0 logit half-widths squared $h_\text{obs}^2 = \big[\frac{1}{2}(\text{logit}(\text{CI}_\text{high}/100) - \text{logit}(\text{CI}_\text{low}/100))\big]^2$ against a quadratic in $x = \ln(\max(d, 10^{-6}))$:
  $$\hat{h}(d) = \sqrt{\max\big(v_0 + v_1 x + v_2 x^2,\; 10^{-8}\big)}, \qquad \text{CI}_{\text{low/high}}(d) = 100 \cdot \text{logistic}\big(\hat{\eta}(d) \mp \hat{h}(d)\big).$$
- **`Prob(DDH >= 70%)` & Borderline Flag:** Fits linear-distance `logit(P/100) ~ d` per formula to emit `prob_dddh_ge_70_f1`, `prob_dddh_ge_70_f2`, and `prob_dddh_ge_70_f3`, plus `borderline_70_flag = (dddh_f2_ci_low < 70.0) & (dddh_f2_ci_high >= 70.0)`.
- **Minimal-Dependency Packaging (`05_admin/bioconda/`):** Installing `dddh` installs `dddh-core`, `dddh`, and optional `share/dddh/{R,workflows}` assets while requiring only `blast >=2.12` and `skani >=0.3` at runtime (`arrow` is loaded lazily via `requireNamespace("arrow")` only when `--parquet-out` is passed to `cache_store.R`).

### 6.4 Out-of-Sample Holdout Validation & MetaCentrum PBS Verification
- **External Holdout Selection (`select_external_holdout.R`):** Curates vertex-disjoint star hubs from deduplicated cohort assemblies while strictly excluding every canonical unordered pair (by filename stem and normalized isolate key) present in `01_data/ggdc_benchmark/milestone2_n56_manifest.tsv`. Pre-registered holdout inputs and frozen native Rust `GGDC3_VALIDATED_N56` predictions live at `01_data/ggdc_benchmark/holdout_external_manifest.tsv` and `01_data/ggdc_benchmark/holdout_external_local_predictions.tsv`.
- **Strict Zero-Refit Scorer (`evaluate_external_holdout.R`):** Asserts `0` overlap with `milestone2_n56_manifest.tsv` and `calibration_status == "GGDC3_VALIDATED_N56"` (`refit_performed = FALSE`), invokes `ingest_ggdc_results.R` on returned GGDC 3.0 CSVs (ingested ground truth stored at `01_data/ggdc_benchmark/holdout_external_ggdc_filled.tsv`), and computes Stage A (`d0/d4/d6` $r$, MAE, RMSE, LoA), Stage B (`dddh_f{1,2,3}_pct`), Model C.I. MAE + empirical coverage, `Prob(DDH >= 70%)` MAE, and 70%/79% boundary concordance overall and on the `60%–80%` F2 dDDH boundary subset.
- **MetaCentrum PBS Pro Smoke Helper (`05_admin/test_metacentrum_pbs.sh`):** Verifies cluster/environment tool resolution, submits a 4-genome (6-pair) synthetic `-profile pbs_metacentrum` (or `-profile local`) Nextflow run with `--use_scratch_cache true --preset ggdc3 --calibrate true --build_tree true`, parses `nextflow_trace.tsv` PBS/native job IDs and Peak RSS, and asserts calibrated `GGDC3_VALIDATED_N56`, FastME tree, and `pair_distances` SQLite outputs.

---

## 7. "Yes, and" Benchmark Acceptance Criteria

All experimental engines, prefilters, and calibration updates must be evaluated against the GGDC 3.0 benchmark panel (`01_data/ggdc_benchmark/milestone2_n56_ggdc_filled.tsv`) using the ratified acceptance gates (`DEC-007`):

| Benchmark Dimension | Metric / Gate | Target Acceptance Threshold | `n = 56` Status (`--preset ggdc3`) |
| :--- | :--- | :--- | :--- |
| **Mathematical Invariants** | Self-distance `d(A,A)`, symmetry `|d(A,B)-d(B,A)|`, repeat coverage | Exact `0.0` (exact IEEE equality); `cov <= 1.0` | **PASS** (29 unit + 12 integration stages) |
| **Stage A: Distance Agreement (`blastn`)** | Pearson $r$, MAE, 95% Bland-Altman LoA vs GGDC 3.0 `d4` | $r \ge 0.999$, MAE $\le 0.002$ | **PASS** ($n=56$: $r = 0.999992$, $\text{MAE} = 0.000355$, $\max = 0.001137$; holdout $n=35$: $r = 0.999989$, $\text{MAE} = 0.000485$, $\max = 0.001482$) |
| **Stage B: Prediction Agreement (GLM)** | Formula 2 dDDH% MAE, 95% LoA, 70% & 79% concordance, Model C.I. | MAE $\le 1.0\%$, LoA within $\pm 2.5\%$, non-grey $\ge 98\%$, CI MAE $< 0.5\%$ | **PASS** ($n=56$ LOO MAE `0.0596%`, LoA `[-0.17%, +0.17%]`, `100%`/`100%`; zero-refit holdout $n=35$: MAE `0.0628 pp`, RMSE `0.0746 pp`, max `0.2002 pp`, LoA `[-0.1360, +0.1577] pp`, `[60%,80%]` $n=11$ MAE `0.0535 pp`, `35/35` at 70%/79%, CI MAE `0.1331`/`0.2106 pp`, `100.0%` coverage, `Prob>=70%` MAE `0.0532 pp`) |
| **`skani` Prefilter Gate** | Recall on reliable GGDC Formula 2 dDDH $> 50\%$ pairs | **0 false negatives** (`100%` recall across biological pairs) | **PASS** (`36/36` = `100%` recall up to `ANI=85%, AF=20%`; `AF >= 5%` filters 1.55%-cov artifact) |
| **Fast Engines (`nucmer`, `mmseqs2`)** | $d_4$ MAE vs `blastn` reference and wall-clock speedup | Pareto-documented (e.g., $\ge 5\times$ faster with explicit MAE/LoA envelope) | Documented (`engine_nucmer` `d4` MAE `0.012376`, `4.4x` slower than `w38`) |
| **50-Batch Throughput** | Worker scaling, oversubscription, cache race rate | `0` cache corruptions, `0` thread oversubscription (`jobs * threads <= cores`) | **PASS** (`50/50` runs, `22.402 s`, `0` corruptions) |

---

## 8. Biological & Algorithmic Guardrails (`status` vs. `qc_flags`)

Real metagenome-assembled and draft-genome comparisons can exhibit two failure modes even when BLAST alignment executes cleanly:
1. **Low-coverage $d_4$ instability:** Distant genomes sharing only ~0.4–4% conserved rRNA/tRNA/housekeeping sequence yield artificially low $d_4$ values ($d_4 = 1 - I / H$ over tiny $H$) despite $d_0 > 0.93$, causing naive $d_4$ clustering to merge cross-phylum genomes.
2. **High-ANI / low-AF mobile-element artifacts:** Unrelated genomes sharing a single ~20–30 kb mobile element or contig can yield `skani_ani >= 95%` over only `~1%` aligned fraction (`min(skani_af_query, skani_af_ref) < 10%`).

To surface these without ever mutating raw pairwise `d0`, `d4`, or `d6` distances:

### 8.1 Execution `status` vs. Biological `qc_flags`
- `status` strictly records execution/prefilter state:
  - `OK` — reciprocal `blastn` + greedy-with-trimming completed (or served from verified `OK` cache).
  - `PREFILTERED_NO_SKANI_HIT` — non-self pair returned no hit from `skani` under active prefiltering (`--prefilter-ani > 0` or `--prefilter-af > 0`); BLAST skipped, distance fields emitted as `NA`.
  - `PREFILTERED_BELOW_ANI_CUTOFF` — `skani_ani < --prefilter-ani`; BLAST skipped, distance fields emitted as `NA`.
  - `PREFILTERED_BELOW_AF_CUTOFF` — `min(skani_af_query, skani_af_ref) < --prefilter-af`; BLAST skipped, distance fields emitted as `NA`.
  - `FAILED` — alignment or QC error (never cached).
- `qc_flags` records sorted semicolon-delimited diagnostic flags (or `NONE` when clean) across TSV outputs, `run_manifest.json` (`summary.qc_flag_counts`), SQLite (`pair_distances.qc_flags`), Parquet, and `calibrate_dddh.R`:
  - `LOW_COVERAGE_D4_UNRELIABLE`: `status == "OK"` and (`mean_cov < --min-mean-cov` [default `0.05`] or (`--min-hsp-total-bp > 0` and `hsp_len_sum < --min-hsp-total-bp`)).
  - `SKANI_HIGH_ANI_LOW_AF`: `skani_ani >= 95.0` and `min(skani_af_query, skani_af_ref) < 10.0`.
  - `DELTA_GC_GT_1PCT`: `delta_gc > 1.0`.
  - `SIZE_ASYMMETRY_GT_2X`: `max(len_query, len_ref) / min(len_query, len_ref) > 2.0`.

### 8.2 `skani` 2D `(ANI, AF)` Prefiltering (`--prefilter-af`)
- `--prefilter-ani <float>` (`[0.0, 100.0]`, default `0.0`) and `--prefilter-af <float>` (`[0.0, 100.0]`, default `0.0`, evaluated on `min(skani_af_query, skani_af_ref)`).
- When either cutoff is positive, `skani` uses `screen = clamp(prefilter_ani - 5.0, 50.0, 80.0)` when `prefilter_ani > 0.0` or `65.0` when only `--prefilter-af` is set.
- Prefiltered rows are never written to the BLAST JSON pair cache, never overwrite existing `OK` rows in `pair_cache.sqlite`, and emit `NA` predictions in `calibrate_dddh.R` while preserving `skani_*`, `delta_gc`, and `qc_flags`.
- `validate_benchmark.R` Stage C evaluates a 2D `(ANI, AF)` prefilter recall grid against GGDC Formula 2 dDDH > 50% pairs.

### 8.3 Downstream Clustering & Tree Guardrails (`cluster_and_tree.R`)
- `--min-mean-cov <float>` (default `0.05`) and `--low-cov-d4-action <mode>`:
  - Defaults to `mask_to_one` when `--metric d4` (and `warn_only` for `d0`/`d6`).
  - `mask_to_one` replaces off-diagonal finite entries where `mean_cov < min_mean_cov` or `qc_flags` contains `LOW_COVERAGE_D4_UNRELIABLE` with `1.0` strictly inside the clustering/FastME matrix, leaving raw TSV values unaltered and logging the exact masked unordered pair count.
  - `warn_only` logs a diagnostic warning and clusters on raw values; `error` aborts.
- `--clamp-negative-branches` (default `FALSE`): `cluster_and_tree.R` always warns whenever `ape::fastme.bal` / `ape::nj` produces negative edge lengths; setting `--clamp-negative-branches TRUE` clamps negative branch lengths to `0.0` in the emitted Newick tree.
