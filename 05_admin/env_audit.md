# Local Environment Audit — `dDDH_tool`

- **Audit Timestamp:** 2026-12-04T10:29:02+01:00
- **Workspace Root:** `~/Documents/dDDH_tool`
- **Host / Kernel:** `muni-kadu-ThinkPad-P16-Gen-3`, `Linux 7.0.0-43-generic #43-Ubuntu SMP PREEMPT_DYNAMIC x86_64`

## 1. Hardware & Storage Capacity

| Resource | Specification / Observed State | Operational Guidance |
| :--- | :--- | :--- |
| **CPU** | Intel(R) Core(TM) Ultra 7 255HX — 1 socket, 20 physical cores, 1 thread/core (20 logical CPUs) | Cap local concurrent `jobs * threads_per_blast <= 20` (default: 20 workers $\times$ 1 thread per `blastn`) to prevent thread oversubscription. |
| **Memory** | 122 GiB RAM (29 GiB used, 43 GiB free, 56 GiB buff/cache, 93 GiB available); 8.0 GiB swap | Abundant for 20 simultaneous single-threaded `blastn` jobs and R/Arrow in-memory tables. |
| **Disk** | `/dev/nvme0n1p2`: 937 GiB total, 525 GiB used, 365 GiB available (59% used) | Sufficient NVMe bandwidth and capacity for cached BLAST DBs, SQLite/Parquet caches, and batch outputs. |

## 2. Compilers, Runtimes, & Package Managers

| Tool | Status on Default `PATH` | Installed Path & Version | Notes |
| :--- | :--- | :--- | :--- |
| `R` / `Rscript` | Available | `/usr/bin/R` — `4.6.2 (2026-10-29)` ("Diversified Portfolio") | Primary language for GLM calibration, validation, clustering, phylogenetics, and plotting. |
| `rustc` / `cargo` | Available | `~/.cargo/bin/rustc`, `cargo` — `1.97.1` | **Selected** for `02_scripts/core_rust/` (pure-`std`, zero external crate dependencies; compiles offline in <1s). |
| `gcc` / `g++` | Available | `/usr/bin/gcc`, `/usr/bin/g++` — `15.2.0` | Available as Rust linker and C/C++ fallback. |
| `clang` | Not installed | — | Not required. |
| `java` (OpenJDK) | Available | `/usr/bin/java` — OpenJDK `25.0.5.1` | Satisfies Nextflow JVM prerequisite (note: `dddh` Conda env explicitly pins `openjdk=21` so Nextflow avoids global JDK 25). |
| `python3` | Available | `~/miniforge3/bin/python3` — `3.13.13` | Not used in core pipeline (Rust + R + Nextflow architecture). |
| `conda` / `mamba` | Available | `~/miniforge3/bin/conda` (`26.7.0`), `mamba` (`2.5.0`) | Provisioned `05_admin/environment.yml`. |
| `micromamba` / `pixi` | Not installed | — | Not required. |
| `git` | Available | `/usr/bin/git` — `2.53.0` | — |

### Verified Installed R Packages (System `R 4.6.2`)

| Package | Version | Role in `dDDH_tool` |
| :--- | :--- | :--- |
| `Rcpp` | `1.1.2` | Optional C++ interop (not needed with Rust CLI core) |
| `ape` | `5.8.1` | Balanced Minimum Evolution (`fastme.bal`) & Newick I/O |
| `arrow` | `26.0.1.1` | Long-format Apache Parquet export/import |
| `DBI` / `RSQLite` | `1.4.0` / `3.54.1` | Synchronized SQLite pair & run cache (`04_results/pair_cache.sqlite`) |
| `jsonlite` | `2.0.0` | Manifest & validation summary JSON I/O |
| `data.table` | `1.18.6.1` | Fast tabular ingestion, joins, and wide matrix pivoting |
| `ggplot2` | `4.0.4.9000` | Distance agreement & Bland-Altman diagnostic plots |
| `optparse` | `1.9.1` | Consistent R CLI script interfaces |
| `testthat` | `3.3.2.9000` | Automated R test support |

## 3. Bioinformatics & Workflow Binaries

None of `blastn`, `makeblastdb`, `skani`, `nucmer`, `mmseqs`, `nextflow`, `sqlite3`, or `apptainer` were exposed on the default login `PATH`. Inspection of local Conda/Mamba installations revealed the following pre-existing binaries:

| Binary | Default `PATH` | Installed Version | Discovered Environment Paths |
| :--- | :--- | :--- | :--- |
| `blastn` | Not on `PATH` | `2.16.0+` (build Mar 28 2025) | `~/miniforge3/envs/quast/bin/blastn`; `~/.local/share/mamba/envs/{antismash,bact_assembly,bakta,ezaai,metasmash,panaroo,prokka}/bin/blastn` |
| `makeblastdb` | Not on `PATH` | `2.16.0+` (build Mar 28 2025) | Same environments as `blastn` above |
| `skani` | Not on `PATH` | `0.3.2` | `~/miniforge3/envs/gtdbtk/bin/skani` |
| `nucmer` (MUMmer4) | Not on `PATH` | `4.0.1` | `~/.local/share/mamba/envs/mummer/bin/nucmer` |
| `mmseqs` | Not on `PATH` | `18.8cc5c` | `~/.local/share/mamba/envs/{seq_tools,ezaai,panaroo,prokka}/bin/mmseqs` |
| `sqlite3` CLI | Not on `PATH` | `3.53.4` | `~/.local/share/mamba/envs/{bact_assembly,clinker,decrippter,deepripp,rnaseq,rrefinder}/bin/sqlite3` (plus `RSQLite 3.54.1` in R) |
| `nextflow` | Missing | — | Provisioned inside unified `dddh` env (`nextflow 26.10.7` + `openjdk 21.0.13.1`). |
| `apptainer` / `singularity` | Missing | — | **Not installed locally.** Use Conda/Mamba `dddh` env locally; Apptainer profile targets HPC (e.g. MetaCentrum). |

## 4. Unified `dddh` Environment (Provisioned & Verified)

Created `~/.local/share/mamba/envs/dddh` from [`05_admin/environment.yml`](environment.yml) using `mamba` (`conda-forge` + `bioconda`, strict channel priority) with `dddh-core` installed at `$CONDA_PREFIX/bin/dddh-core`:
- `dddh-core`: `0.1.0`
- `blastn` / `makeblastdb`: `2.16.0+`
- `skani`: `0.3.2`
- `nucmer` (MUMmer4): `4.0.1`
- `mmseqs`: `20.ae60e`
- `nextflow`: `26.10.7`
- `openjdk`: `21.0.13.1-condaforge` (avoids global JDK 25)
- `sqlite`: `3.54.1`
- `R`: `4.5.3` (`ape 5.8-1`, `arrow 25.0.1`, `DBI 1.4.0`, `RSQLite 3.54.1`, `jsonlite 2.0.0`, `data.table 1.18.6.1`, `ggplot2 4.0.5`, `optparse 1.9.1`, `testthat 3.3.2`)

Note: `rust` was excluded from the runtime YAML to keep `conda-forge`/`bioconda` solving clean; `dddh-core` is compiled with the local Rust toolchain (`1.97.1`) and installed into `$CONDA_PREFIX/bin` via [`05_admin/setup_metacentrum.sh`](setup_metacentrum.sh). Exported history spec: [`05_admin/environment_from_history.yml`](environment_from_history.yml).

## 5. Architecture Selection Rationale

- **Compute Bottleneck (`02_scripts/core_rust/`):** Chose **Rust (`1.97.1`)** over `C++/Rcpp` because Rust is natively available, builds a zero-dependency static-like binary (`dddh-core`) using only `std` (offline-safe, deterministic), enforces memory/thread safety across parallel BLAST pipe consumers, and streams `blastn` tabular stdout directly into greedy-with-trimming HSP resolution without intermediate raw BLAST files on disk.
- **Statistical & Validation Layer (`02_scripts/R/`):** Uses **R (`4.5.3`)** inside the unified `dddh` Conda/Mamba environment (also verified compatible with host R `4.6.2`) where all required CRAN packages (`ape`, `arrow`, `DBI`, `RSQLite`, `data.table`, `ggplot2`, `optparse`, `jsonlite`, `testthat`) are installed.
- **Python:** Omitted from core execution to avoid unnecessary runtime heterogeneity.
