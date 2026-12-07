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
  - invalid non-IUPAC nucleotide characters outside `ACGTRYKMSWBDHVN` (case-insensitive; rejects protein FASTAs or corrupt files).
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

> **Note (`8-Pair GGDC 3.0 Pilot Verified; Pending 56-Pair Sign-Off`):** Stage A evaluation on the initial 8 real GGDC 3.0 pairs showed that GGDC 3.0 Formula 2 ($d_4$) defines HSP length $H_s$ using **alignment column count (`aln_len`)** (`--hsp-len-metric aln_len`, achieving $d_4$ $r = 0.999990$, $\text{MAE} = 0.000198$ at `--word-size 38 --trim-mode btop_exact --dust no`), whereas Formula 1 ($d_0$) aligns closely with `btop_query_only` + `mean_span` + soft DUST masking ($d_0$ $\text{MAE} = 0.000055$). All metrics remain exposed via `--hsp-len-metric` (`mean_span | query_span | aln_len`).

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
| `-word_size` | `11` (`blastn` default; configurable) | **Pilot Verified (n=8); Pending n=56 Sign-Off** | Meier-Kolthoff et al. (2013) identified `word_size = 38` as optimal for $d_4$; on 8 real GGDC 3.0 pairs, `-word_size 38` + `--hsp-len-metric aln_len` achieved $d_4$ $r = 0.999990$ ($\text{MAE} = 0.000198$) vs $r = 0.415511$ ($\text{MAE} = 0.029584$, max error `0.211177`) at `-word_size 11`. |
| `-dust` / `-soft_masking` | `no` / `false` (configurable) | **Pilot Verified (n=8); Pending n=56 Sign-Off** | `-dust no -soft_masking false` minimizes Formula 2 ($d_4$) MAE (`0.000198` vs `0.000212` for soft masking), whereas soft DUST masking `-dust "20 64 1" -soft_masking true` + `btop_query_only` + `mean_span` matches GGDC 3.0 Formula 1 ($d_0$ MAE `0.000055`). |
| `-reward` / `-penalty` / `--blast-arg` | `blastn` defaults (`2/-3/5/2/100`) | **Pilot Verified (n=8): BLAST+ `2/-3`** | Overriding `-reward 1 -penalty -3` via repeatable `--blast-arg` degrades Formula 2 $d_4$ MAE from `0.000198` to `0.018518`, confirming GGDC 3.0 runs BLAST+ `2/-3` defaults. Custom BLAST+ flags can be injected safely via `--blast-arg <token>` (included in `param_hash`). |
| `min_hsp_len` & tie-break | `1` bp; `bitscore` DESC then `evalue` ASC | **Pilot Verified (`btop_exact` / `aln_len` n=8)** | `btop_exact` with `bitscore` DESC then `evalue` ASC matches GGDC 3.0 $d_4$ within `0.000425` max error across all 8 pilot pairs. |
| GLM calibration coefficients (dDDH%, CIs & `Prob. DDH >= 70%`) | `calibrate_dddh.R --transform log` (`PILOT_FIT_N8_AWAITING_UPPER_RANGE`) | **Empirical Model Form Verified (n=8)** | `logit(dDDH/100) ~ log(d)` over $d \in (0, 1)$ with exact boundary physics ($d \le 0 \to 100\%$, $d \ge 1 \to 0\%$) achieves `0.1066%` LOO-CV MAE on Formula 2 vs `2.6884%` for linear `logit ~ d`; `prob_dddh_ge_70_f2` uses linear `logit ~ d4` (`0.3610%` LOO-CV MAE). `ingest_ggdc_results.R` natively parses real 15-column 2-row GGDC 3.0 CSVs (empty Row-2 Col-15 under `G+C difference`, `[low - high%]` CIs, `Prob. DDH >= 70%`). |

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

---

## 7. "Yes, and" Benchmark Acceptance Criteria

All experimental engines, prefilters, and calibration updates must be evaluated against the GGDC 3.0 benchmark panel (`01_data/ggdc_benchmark/`) using the following acceptance gates (`TODO_CONFIRM_WITH_PI` in `DECISIONS.md`):

| Benchmark Dimension | Metric / Gate | Target Acceptance Threshold | Failure Action |
| :--- | :--- | :--- | :--- |
| **Mathematical Invariants** | Self-distance `d(A,A)`, symmetry `|d(A,B)-d(B,A)|`, repeat coverage | Exact `0.0` (exact IEEE equality); `cov <= 1.0` | Block release; fix core Rust logic |
| **Stage A: Distance Agreement (`blastn`)** | Pearson $r$, MAE, 95% Bland-Altman LoA vs GGDC 3.0 `d4` | $r \ge 0.999$, MAE $\le 0.002$ (`TODO_CONFIRM_WITH_PI`) | Audit BLAST+ flags (`-word_size`, `-dust`, `-evalue`, trim tie-break) |
| **Stage B: Prediction Agreement (GLM)** | Formula 2 dDDH% MAE, RMSE, 70% & 79% concordance | MAE $\le 1.0\%$ dDDH; $\ge 98\%$ concordance outside `[65%, 75%]` grey zone | Compare published Meier-Kolthoff 2013 GLM vs empirical GGDC 3.0 recalibration |
| **`skani` Prefilter Gate** | Recall on pairs with GGDC Formula 2 dDDH $> 50\%$ | **0 false negatives** (`100%` recall at chosen `skani` ANI cutoff) and $\ge 5\times$ speedup on sparse sets | Lower `skani` prefilter ANI threshold until 0 FN with safety margin |
| **Fast Engines (`nucmer`, `mmseqs2`)** | $d_4$ MAE vs `blastn` reference and wall-clock speedup | Pareto-documented (e.g., $\ge 5\times$ faster with explicit MAE/LoA envelope) | Keep strictly labeled `EXPERIMENTAL_FAST_APPROX` |
| **50-Batch Throughput** | Worker scaling, oversubscription, cache race rate | `0` cache corruptions, `0` thread oversubscription (`jobs * threads <= cores`) | Enforce Nextflow `maxForks` + atomic rename |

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
