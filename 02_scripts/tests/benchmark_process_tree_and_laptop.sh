#!/usr/bin/env bash
# benchmark_process_tree_and_laptop.sh — Experiment E: Measure true whole-process-tree
# aggregate Peak RSS (dddh-core parent + all concurrent blastn/makeblastdb/skani children)
# alongside /usr/bin/time -v ru_maxrss across 4-core laptop, 8-core laptop, and 18-core
# workstation profiles.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
cd "${PROJECT_ROOT}"

RESUME_MODE="false"
if [[ "${1:-}" == "--resume" ]]; then
  RESUME_MODE="true"
fi

RESULTS_DIR="04_results/v3_experiments/experiment_e"
OUTPUT_TSV="${RESULTS_DIR}/process_tree_rss_and_laptop.tsv"
LADDER_DIR="04_results/benchmarks/ladders"
SAMPLER_SCRIPT="02_scripts/tests/sample_process_tree_rss.py"

mkdir -p "${RESULTS_DIR}"

if [[ ! -f "${OUTPUT_TSV}" || "${RESUME_MODE}" != "true" ]]; then
  printf "profile_label\ttrack\tn_genomes\tworker_jobs\tprefilter_ani\tprefilter_af\ttotal_pairs\tok_pairs\tprefiltered_pairs\twall_clock_sec\tsingle_process_ru_maxrss_mb\tdddh_core_peak_rss_mb\tchildren_peak_rss_mb\ttree_aggregate_peak_rss_mb\tpeak_process_count\tcpu_pct\n" > "${OUTPUT_TSV}"
fi

row_already_completed() {
  local target_track="$1"
  local target_genomes="$2"
  local target_jobs="$3"
  awk -F'\t' -v track_key="${target_track}" -v genome_key="${target_genomes}" -v jobs_key="${target_jobs}" \
    'NR > 1 && $2 == track_key && $3 == genome_key && $4 == jobs_key { found = 1 } END { exit(found ? 0 : 1) }' \
    "${OUTPUT_TSV}"
}

run_measured_profile() {
  local profile_label="$1"
  local track_name="$2"
  local genome_count="$3"
  local worker_jobs="$4"
  local ladder_file="$5"
  local prefilter_ani="$6"
  local prefilter_af="$7"

  if [[ "${RESUME_MODE}" == "true" ]] && row_already_completed "${track_name}" "${genome_count}" "${worker_jobs}"; then
    echo "[SKIP] ${profile_label} (${track_name}, genomes=${genome_count}, jobs=${worker_jobs}) already recorded."
    return 0
  fi

  local scratch_work
  scratch_work="$(mktemp -d /tmp/dddh_expe_XXXXXX)"
  local run_tsv="${scratch_work}/all_vs_all.tsv"
  local metrics_json="${scratch_work}/metrics.json"
  local cache_root="${scratch_work}/cache_tmp"

  echo "[RUN] ${profile_label} :: ${track_name} :: genomes=${genome_count} :: jobs=${worker_jobs} ..."
  python3 "${SAMPLER_SCRIPT}" "${metrics_json}" -- \
    dddh all-vs-all \
      --inputs "${ladder_file}" \
      --out "${run_tsv}" \
      --preset ggdc3 --calibrate --ani --bootstrap 100 \
      --prefilter-ani "${prefilter_ani}" \
      --prefilter-af "${prefilter_af}" \
      --jobs "${worker_jobs}" --threads-per-blast 1 \
      --cache-dir "${cache_root}" --no-cache

  local summary_line
  summary_line="$(python3 - "${metrics_json}" "${run_tsv}" "${profile_label}" "${track_name}" "${genome_count}" "${worker_jobs}" "${prefilter_ani}" "${prefilter_af}" <<'PY'
import csv, json, sys
metrics_path, tsv_path, profile_label, track_name, genome_count, worker_jobs, prefilter_ani, prefilter_af = sys.argv[1:9]
with open(metrics_path, "r", encoding="utf-8") as metrics_file:
    metrics_data = json.load(metrics_file)
total_pairs = 0
ok_pairs = 0
prefiltered_pairs = 0
with open(tsv_path, "r", encoding="utf-8") as tsv_file:
    tsv_reader = csv.DictReader(tsv_file, delimiter="\t")
    for pair_row in tsv_reader:
        total_pairs += 1
        if pair_row.get("status") == "OK":
            ok_pairs += 1
        else:
            prefiltered_pairs += 1
fields = [
    profile_label,
    track_name,
    genome_count,
    worker_jobs,
    prefilter_ani,
    prefilter_af,
    str(total_pairs),
    str(ok_pairs),
    str(prefiltered_pairs),
    f"{metrics_data['wall_clock_sec']:.2f}",
    f"{metrics_data['single_process_ru_maxrss_mb']:.2f}",
    f"{metrics_data['dddh_core_peak_rss_mb']:.2f}",
    f"{metrics_data['children_peak_rss_mb']:.2f}",
    f"{metrics_data['tree_aggregate_peak_rss_mb']:.2f}",
    str(metrics_data["peak_process_count"]),
    f"{metrics_data['cpu_pct']:.1f}",
]
print("\t".join(fields))
PY
)"
  printf "%s\n" "${summary_line}" >> "${OUTPUT_TSV}"
  echo "[DONE] ${summary_line}"
  rm -rf "${scratch_work}"
}

run_measured_profile "Laptop_4core"      "microbacterium_prefiltered" 64  4  "${LADDER_DIR}/microbacterium_N064.txt" 80.0 5.0
run_measured_profile "Laptop_8core"      "microbacterium_prefiltered" 64  8  "${LADDER_DIR}/microbacterium_N064.txt" 80.0 5.0
run_measured_profile "Workstation_18core" "microbacterium_prefiltered" 64  18 "${LADDER_DIR}/microbacterium_N064.txt" 80.0 5.0
run_measured_profile "Workstation_18core" "microbacterium_prefiltered" 128 18 "${LADDER_DIR}/microbacterium_N128.txt" 80.0 5.0
run_measured_profile "Laptop_4core"      "microbacterium_prefiltered" 128 4  "${LADDER_DIR}/microbacterium_N128.txt" 80.0 5.0
run_measured_profile "Workstation_18core" "streptomyces_prefiltered"   64  18 "${LADDER_DIR}/streptomyces_N064.txt"   85.0 5.0

echo "=== EXPERIMENT E COMPLETE ==="
cat "${OUTPUT_TSV}"
