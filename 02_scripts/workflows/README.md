# High-Throughput Batch Execution (`02_scripts/workflows/`)

This workflow orchestrates resumable multi-batch execution using `dddh-core batch` with strict 1-thread-per-worker concurrency (no thread oversubscription).

## Prerequisites

1. Run the portable setup script (creates the `dddh` Mamba environment, builds `dddh-core`, installs it into `$CONDA_PREFIX/bin/dddh-core`, and runs `--strict-env` tests):
   ```bash
   bash 05_admin/setup_metacentrum.sh
   ```
2. Or invoke commands inside the `dddh` environment via `mamba run -n dddh ...` (ensures `blastn 2.16.0+`, `skani 0.3.2`, `nextflow 26.10.7`, `openjdk 21`, and `R` all resolve consistently).

## Running 50 Concurrent Batches

### 1. Direct Rust Batch Mode (No Nextflow Required Locally)
```bash
mamba run -n dddh dddh-core batch \
  --manifest-in path/to/pairs_manifest.tsv \
  --out 04_results/batch_pairs.tsv \
  --manifest 04_results/run_manifest.json \
  --jobs 20 \
  --threads-per-blast 1 \
  --ani
```

### 2. Nextflow Local Profile (20 Cores Capped)
```bash
mamba run -n dddh nextflow run 02_scripts/workflows/dddh_pipeline.nf \
  -profile local \
  --pairs_manifest path/to/pairs_manifest.tsv \
  --batch_size 25 \
  --ani true \
  -resume
```

### 3. Nextflow HPC / MetaCentrum PBS Profile (50 Concurrent Batches)
```bash
mamba run -n dddh nextflow run 02_scripts/workflows/dddh_pipeline.nf \
  -profile pbs_metacentrum \
  --pairs_manifest path/to/pairs_manifest.tsv \
  --batch_size 25 \
  --ani true \
  --prefilter_ani 80.0 \
  -resume
```
The `pbs_metacentrum` profile sets `executor = 'pbspro'`, `queueSize = 50`, `maxForks = 50`, `cpus = 1`, and stages BLAST databases onto node-local `$SCRATCHDIR` to avoid shared filesystem contention.
