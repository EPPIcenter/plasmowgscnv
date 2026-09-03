/*
 * De-novo coverage-bias clustering (Part B): assign samples to cohorts by their genome-wide
 * relative-coverage profile, so gCNV trains only same-bias samples together. Produces a cohort
 * manifest that COVERAGE_GCNV can consume.
 */

process MAKE_CORE_WINDOWS {
    tag 'core_windows'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path regions_class

    output:
    path 'core_windows.bed', emit: windows

    script:
    def contigs = params.target_contigs.join(',')
    """
    python -m pf_cnv.exclude --regions ${regions_class} --mode core \\
        --contigs ${contigs} --window ${params.cluster_window_size} \\
        --min-tile ${params.cluster_min_tile} --out core_windows.bed
    """
}

process MOSDEPTH_WINDOWS {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    // Off by default -- one file per sample per window set, which gets large at small windows.
    // Enable with --publish_cluster_mosdepth true when the profiles are wanted directly
    // (re-thresholding stable-region analyses, cluster_explore.py, finer-window reruns).
    publishDir "${params.outdir}/cluster/mosdepth", mode: params.publish_dir_mode,
               enabled: params.publish_cluster_mosdepth

    input:
    tuple val(sample_id), path(bam), path(bai)
    path windows

    output:
    path "${sample_id}.regions.bed.gz", emit: regions

    script:
    """
    mosdepth -x -n -t ${task.cpus} --by ${windows} ${sample_id} ${bam}
    """
}

process COVERAGE_CLUSTER {
    tag "${params.cluster_k}-clusters"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/cluster", mode: params.publish_dir_mode

    input:
    path regions
    path exclude_regions, stageAs: 'exclude/*'

    output:
    path 'cohort_manifest.tsv', emit: manifest
    path 'cluster_profile.tsv', emit: profile
    path 'cluster_centroids.tsv', emit: centroids
    path 'cluster_excluded_samples.tsv', emit: excluded

    script:
    // Windows overlapping a KNOWN CNV locus are dropped before clustering. Clustering groups by
    // library bias, but it runs on depth, and a complete deletion is ~8x larger there than any bias
    // difference -- measured on the 2204-sample run, 4 windows (0.19% of the genome) explained 60.7%
    // of one cluster's separation, so carriers self-segregated into a cluster with 8 neutrals and
    // gCNV skipped it. Costs ~1% of the genome.
    def excl = exclude_regions.name != 'NO_EXCLUDE.txt'
        ? "--exclude-regions ${exclude_regions instanceof List ? exclude_regions.join(' ') : exclude_regions}"
        : ''

    def k_arg = params.cluster_k ? "--k ${params.cluster_k}" : "--distance-threshold ${params.cluster_distance_threshold}"
    // Depth gate. Off by default: excluding is not free -- on the 2204-sample cohort a 5x cut
    // would have removed 42 known carriers, 22 of which the pipeline currently calls.
    def depth_arg = "--min-median-depth ${params.cluster_min_median_depth} " +
                    "--out-excluded cluster_excluded_samples.tsv"
    """
    python -m pf_cnv.cluster --regions ${regions.join(' ')} ${excl} \\
        ${k_arg} --linkage ${params.cluster_linkage} \\
        --min-callable-frac ${params.cluster_min_callable_frac} \\
        --out cohort_manifest.tsv --out-profile cluster_profile.tsv \\
        ${depth_arg} \\
        --out-centroids cluster_centroids.tsv
    """
}

process CLUSTER_MATCH {
    // Route NEW samples to the nearest saved cluster (by mosdepth profile vs the library centroids).
    tag 'cluster_match'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/cluster", mode: params.publish_dir_mode

    input:
    path regions
    path centroids

    output:
    path 'matched_manifest.tsv', emit: manifest

    script:
    def maxd = params.cluster_match_max_distance ? "--max-distance ${params.cluster_match_max_distance}" : ''
    def fb = params.cluster_match_fallback_cohort ? "--fallback-cohort ${params.cluster_match_fallback_cohort}" : ''
    """
    python -m pf_cnv.cluster_match --centroids ${centroids} --regions ${regions.join(' ')} \\
        ${maxd} ${fb} --out matched_manifest.tsv --out-distances match_distances.tsv
    """
}
