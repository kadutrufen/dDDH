nextflow.enable.dsl = 2

/*
 * GBDP Formula 2 (d4)-based Local dDDH Estimator — Resumable Batch Pipeline
 *
 * Schedules up to `params.max_concurrent_batches` (default 50, capped at 20 in local profile)
 * single-thread dddh-core batch workers without CPU oversubscription, syncs outputs into
 * 04_results/pair_cache.sqlite + Parquet, and optionally builds FastME trees.
 */

params.pairs_manifest          = null
params.batch_size              = 25
params.max_concurrent_batches  = 50
params.threads_per_blast       = 1
params.engine                  = "blastn"
params.word_size               = null
params.bootstrap               = 0
params.trim_mode               = "btop_exact"
params.evalue                  = "10"
params.dust                    = "no"
params.soft_masking            = "false"
params.ani                     = false
params.prefilter_ani           = 0.0
params.prefilter_af            = 0.0
params.min_mean_cov            = 0.05
params.min_hsp_total_bp        = 0
params.outdir                  = "${projectDir}/../../04_results/nextflow_run"
params.cache_dir               = "${projectDir}/../../04_results/cache"
params.sqlite_path             = "${projectDir}/../../04_results/pair_cache.sqlite"
params.dddh_bin                = "dddh-core"
params.r_scripts_dir           = "${projectDir}/../R"
params.build_tree              = false
params.use_scratch_cache       = false

process SPLIT_PAIRS_TO_CHUNKS {
    tag "chunk_manifest"
    executor 'local'

    input:
    path pairs_manifest
    val launch_directory

    output:
    path "chunk_*.tsv"

    script:
    """
    awk -F'\t' -v OFS='\t' -v batch_size="${params.batch_size}" -v launch_dir="${launch_directory}" '
      function resolve_absolute_path(raw_path) {
        if (substr(raw_path, 1, 1) == "/") return raw_path
        return launch_dir "/" raw_path
      }
      NR==1 && (\$1=="fasta_a" || \$1=="query_fasta" || \$1=="query") { header_line="fasta_a\tfasta_b"; next }
      /^[[:space:]]*\$/ || /^#/ { next }
      {
        chunk_index = int(pair_counter / batch_size) + 1
        chunk_filename = sprintf("chunk_%04d.tsv", chunk_index)
        if (!(chunk_filename in seen_chunks)) {
          seen_chunks[chunk_filename] = 1
          if (header_line != "") print header_line > chunk_filename
        }
        print resolve_absolute_path(\$1), resolve_absolute_path(\$2) >> chunk_filename
        pair_counter++
      }
    ' "${pairs_manifest}"
    """
}

process RUN_BATCH_CHUNK {
    tag "${chunk_tsv.baseName}"
    cpus params.threads_per_blast.toString().toInteger()
    maxForks params.max_concurrent_batches.toString().toInteger()

    input:
    path chunk_tsv

    output:
    path "${chunk_tsv.baseName}.dddh.tsv", emit: tsv
    path "${chunk_tsv.baseName}.manifest.json", emit: manifest

    script:
    def cache_root_dir = (System.getenv('SCRATCHDIR') && params.use_scratch_cache)
        ? "\$SCRATCHDIR/dddh_cache"
        : "${params.cache_dir}"
    def ani_flag = params.ani.toString().toBoolean() ? "--ani" : ""
    def prefilter_ani_flag = params.prefilter_ani.toString().toDouble() > 0.0
        ? "--prefilter-ani ${params.prefilter_ani}"
        : ""
    def prefilter_af_flag = params.prefilter_af.toString().toDouble() > 0.0
        ? "--prefilter-af ${params.prefilter_af}"
        : ""
    def engine_flag = "--engine ${params.engine}"
    def word_size_flag = (params.word_size != null && params.word_size.toString().trim() != "")
        ? "--word-size ${params.word_size}"
        : ""
    def bootstrap_flag = params.bootstrap.toString().toInteger() > 0
        ? "--bootstrap ${params.bootstrap}"
        : ""
    def min_mean_cov_flag = "--min-mean-cov ${params.min_mean_cov}"
    def min_hsp_total_bp_flag = params.min_hsp_total_bp.toString().toLong() > 0L
        ? "--min-hsp-total-bp ${params.min_hsp_total_bp}"
        : ""
    """
    mkdir -p "${cache_root_dir}"
    "${params.dddh_bin}" batch \
      --manifest-in "${chunk_tsv}" \
      --out "${chunk_tsv.baseName}.dddh.tsv" \
      --manifest "${chunk_tsv.baseName}.manifest.json" \
      --cache-dir "${cache_root_dir}" \
      --jobs 1 \
      ${engine_flag} \
      --threads-per-blast ${params.threads_per_blast} \
      --trim-mode "${params.trim_mode}" \
      --evalue "${params.evalue}" \
      --dust "${params.dust}" \
      --soft-masking "${params.soft_masking}" \
      ${word_size_flag} ${bootstrap_flag} \
      ${min_mean_cov_flag} ${min_hsp_total_bp_flag} \
      ${ani_flag} ${prefilter_ani_flag} ${prefilter_af_flag}
    """
}

process AGGREGATE_AND_CACHE {
    tag "aggregate"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path tsv_files
    path manifest_files

    output:
    path "all_pairs.tsv", emit: all_tsv
    path "all_pairs.parquet", emit: parquet

    script:
    """
    mapfile -t CHUNK_TSV_LIST < <(ls -1 *.dddh.tsv | sort)
    mapfile -t CHUNK_MANIFEST_LIST < <(ls -1 *.manifest.json | sort)

    head -n 1 "\${CHUNK_TSV_LIST[0]}" > all_pairs.tsv
    for chunk_tsv_file in "\${CHUNK_TSV_LIST[@]}"; do
      tail -n +2 "\${chunk_tsv_file}" >> all_pairs.tsv
    done

    TSV_CSV_PATHS=\$(IFS=,; echo "\${CHUNK_TSV_LIST[*]}")
    MANIFEST_CSV_PATHS=\$(IFS=,; echo "\${CHUNK_MANIFEST_LIST[*]}")

    Rscript "${params.r_scripts_dir}/cache_store.R" \
      --tsv "\${TSV_CSV_PATHS}" \
      --manifest "\${MANIFEST_CSV_PATHS}" \
      --sqlite "${params.sqlite_path}" \
      --parquet-out "all_pairs.parquet"
    """
}

process CLUSTER_AND_TREE {
    tag "fastme_tree"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path all_tsv

    output:
    path "d4_matrix.tsv"
    path "fastme_tree.nwk"
    path "d4_clusters.tsv"

    script:
    def prefilter_active = (params.prefilter_ani.toString().toDouble() > 0.0) || (params.prefilter_af.toString().toDouble() > 0.0)
    def prefilter_fill_flag = prefilter_active
        ? "--prefilter-fill-dist 1.0"
        : ""
    """
    Rscript "${params.r_scripts_dir}/cluster_and_tree.R" \
      --tsv "${all_tsv}" \
      --metric d4 \
      --min-mean-cov ${params.min_mean_cov} \
      --low-cov-d4-action mask_to_one \
      --matrix-out d4_matrix.tsv \
      --tree-out fastme_tree.nwk \
      --clusters-out d4_clusters.tsv \
      ${prefilter_fill_flag}
    """
}

workflow {
    if (!params.pairs_manifest) {
        error "Provide --pairs_manifest <path_to_2col_pairs.tsv> (columns: fasta_a<TAB>fasta_b)"
    }
    manifest_channel = Channel.fromPath(params.pairs_manifest, checkIfExists: true)
    chunks_channel   = SPLIT_PAIRS_TO_CHUNKS(manifest_channel, workflow.launchDir.toString()).flatten()
    batch_outputs    = RUN_BATCH_CHUNK(chunks_channel)
    aggregated_out   = AGGREGATE_AND_CACHE(batch_outputs.tsv.collect(), batch_outputs.manifest.collect())

    if (params.build_tree.toString().toBoolean()) {
        CLUSTER_AND_TREE(aggregated_out.all_tsv)
    }
}
