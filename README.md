# `dDDH` — Local GBDP Formula 2 ($d_4$) dDDH Estimator

[![CI](https://github.com/kadutrufen/dDDH/actions/workflows/ci.yml/badge.svg)](https://github.com/kadutrufen/dDDH/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25193381.svg)](https://doi.org/10.5281/zenodo.25193381)

`dddh` (repository `dDDH`) computes whole-genome Genome BLAST Distance Phylogeny (GBDP) distances ($d_0$, $d_4$, $d_6$) and GGDC 3.0-calibrated digital DNA–DNA hybridization (dDDH%) estimates locally from bacterial assemblies without shredding genomes into ANIb windows. A standard-library-only Rust core (`dddh-core`, zero third-party Cargo crates) handles streaming FASTA QC, reciprocal alignment trimming, bootstrapping, and native calibration requiring only `blast >=2.12` and `skani >=0.3` at runtime (zero R runtime dependency).

## Quickstart

### Install

```bash
git clone https://github.com/kadutrufen/dDDH.git
cd dDDH
bash 05_admin/setup_metacentrum.sh   # provisions the pinned 'dddh' Conda/Mamba env, builds dddh-core, runs tests
mamba activate dddh
dddh version
```

*Lean runtime (zero R):* build directly into any prefix containing `blast >=2.12`, `skani >=0.3`, and `rust` via `PREFIX="$CONDA_PREFIX" bash 05_admin/bioconda/build.sh` (Bioconda recipe staged under [`05_admin/bioconda/`](05_admin/bioconda/meta.yaml)).

### Pairwise Estimation (`dddh pair`)

```bash
dddh pair \
  --fasta-a genome_A.fna \
  --fasta-b genome_B.fna \
  --calibrate \
  --bootstrap 100 \
  --ani \
  --out results/pair_ab.tsv
```

Additional subcommands (`dddh query`, `dddh all-vs-all`, `dddh batch`) support `--prefilter-ani`, `--prefilter-af`, `--jobs`, optional SQLite/Parquet caching (`--sync-sqlite`, `--parquet-out`), and FastME trees (`--build-tree`). See [`03_docs/BENCHMARKS.md`](03_docs/BENCHMARKS.md#5-extended-cli-validation--figure-reproduction-commands) for full examples.

### Concurrent Batch Pipeline (Nextflow)

```bash
nextflow run 02_scripts/workflows/dddh_pipeline.nf \
  -c 02_scripts/workflows/nextflow.config \
  -profile local \
  --pairs_manifest pairs_manifest.tsv \
  --batch_size 25 \
  --bootstrap 100 \
  --calibrate true \
  --build_tree true
```

Use `-profile pbs_metacentrum` on PBS Pro clusters to enable per-node `$SCRATCHDIR` caching (or verify via `bash 05_admin/test_metacentrum_pbs.sh`).

## Key Capabilities

- **True reciprocal GBDP:** Aligns full canonical contigs with `blastn` (default `--preset ggdc3`, `word_size = 38`, `aln_len`, `btop_query_only`) or experimental `nucmer --maxmatch`, avoiding ANIb window-slicing artifacts.
- **Zero-R native calibration:** Embeds the `GGDC3_VALIDATED_N56` log-distance GLM directly inside `dddh-core --calibrate`, outputting F1/F2/F3 dDDH%, GGDC-matched Model C.I. envelopes, `Prob(DDH >= 70%)`, and borderline species calls.
- **Deterministic & QC-transparent:** Canonical `genome_sha256` hashing ensures exact `(A, B) == (B, A)` symmetry and contig-order invariance; `qc_flags` surface low coverage, high-ANI/low-AF mobile elements, `ΔGC > 1%`, and size asymmetry without distorting raw distances.
- **High-throughput & bounded memory:** Combines `skani` 2D `(ANI, AF)` prefiltering, zero-retention streaming FASTA QC (`849.7 MB` Peak RSS at `N = 128` ~8.3 Mb *Streptomyces*), parallel atomic `makeblastdb` staging, and LPT pair scheduling.
- **Reproducible orchestration:** Content-addressed lock-free pair caches (`JSON`), deterministic `SplitMix64` HSP pseudo-bootstrapping (`--bootstrap`), Nextflow DSL2 scaling, and optional R SQLite/Parquet sync and FastME phylogenetics.

## Validation Summary

- **Calibration (`n = 56` real GGDC 3.0 pairs, `25.4%–99.4%` F2 dDDH):** $d_4$ Pearson $r = 0.999992$ ($\text{MAE} = 0.000355$), Formula 2 LOO-CV dDDH $\text{MAE} = 0.0596\text{ pp}$ (grouped leave-one-hub-out CV `0.0631 pp`; 95% LoA `[-0.1656, +0.1658] pp`), and `100.0%` (`56/56`, 95% Clopper–Pearson CI `93.62%–100%`) concordance at both 70% species and 79% subspecies cutoffs.
- **External holdout (`n = 35` pre-specified unseen pairs, frozen at commit `befb564`, 4 genera, zero refitting):** $d_4$ $r = 0.999989$ ($\text{MAE} = 0.000485$), Formula 2 dDDH $\text{MAE} = 0.0628\text{ pp}$ (`0.0535 pp` across `n = 11` in `[60%, 80%]`), GGDC-calibrated Model C.I. bound MAE `0.1331 / 0.2106 pp` (all `35/35` GGDC points within bounds), and `100.0%` (`35/35`, 95% CI `90.00%–100%`) concordance at 70% and 79% — outperforming calibrated 1,020-bp shredded ANIb (`0.5228 pp` MAE, `20.3x` slower) and `skani` ANI (`1.3340 pp` MAE).
- **Scaling & memory (`N = 2..128`, 18 workers):** Up to `7.55x` faster baseline (`7.86x` post-streaming) with `skani` prefiltering (`162.1 s` baseline / `155.6 s` streaming for 128 *Microbacterium* at `8.23%` pass rate; `1,437.5 s` / `1,451.8 s` for 128 *Streptomyces* at `17.96%` pass rate), `15.57x` parallel `makeblastdb` speedup (`7,943 -> 510 ms`), and `61.5%–69.9%` lower single-process Peak RSS after zero-retention streaming — see [`03_docs/BENCHMARKS.md`](03_docs/BENCHMARKS.md) for all full tables, whole-process-tree RSS, 4/8-core laptop benchmarks, and in-silico stress tests.

![GGDC 3.0 Empirical Validation across n = 56 calibration and n = 35 external holdout pairs](03_docs/figures/ggdc_validation_figure.png)

## Repository Layout

| Path | Contents |
| :--- | :--- |
| [`01_data/ggdc_benchmark/`](01_data/ggdc_benchmark/) | Pre-registered `n = 56` calibration and `n = 35` external holdout manifests, local predictions, and GGDC 3.0 ground-truth tables |
| [`02_scripts/core_rust/`](02_scripts/core_rust/Cargo.toml) & [`cli/dddh`](02_scripts/cli/dddh) | Pure-`std` Rust GBDP core (`dddh-core`), embedded `GGDC3_VALIDATED_N56` model JSON, and portable CLI wrapper |
| [`02_scripts/R/`](02_scripts/R/) & [`workflows/`](02_scripts/workflows/dddh_pipeline.nf) | Optional R helpers (SQLite/Parquet sync, calibration, GGDC bridge, FastME trees, manuscript figures) and Nextflow DSL2 pipeline |
| [`02_scripts/tests/`](02_scripts/tests/run_tests.sh) | 12-stage strict-environment integration test suite, parameter sweeps, 50-batch concurrency stress test, and `2 -> 128` scaling benchmark |
| [`03_docs/`](03_docs/BENCHMARKS.md) & [`05_admin/`](05_admin/verify_and_push.sh) | Benchmarks (`BENCHMARKS.md`), math spec (`SPEC.md`), decision log (`DECISIONS.md`), Conda/Bioconda recipe, and 6-gate release script |

## License & Citation

Released under the [MIT License](LICENSE).

A formal manuscript is in preparation. In the meantime, please cite the frozen `v0.1.0` software archive (Version DOI `10.5281/zenodo.25193381`; Concept DOI for all versions `10.5281/zenodo.25193380`) together with the foundational GBDP/GGDC publications (Henz et al. 2005; Auch et al. 2010a, 2010b; Meier-Kolthoff et al. 2013, 2022):

```bibtex
@software{dddh_tool,
  title     = {dDDH: Local GBDP Formula 2 (d4)-based digital DNA-DNA hybridization estimator},
  author    = {Madureira Trufen, Carlos Eduardo and Bezd{\'i}{\v{c}}ek Kr{\'a}lov{\'a}, Stanislava},
  year      = {2026},
  version   = {0.1.0},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25193381},
  url       = {https://doi.org/10.5281/zenodo.25193381}
}
```
