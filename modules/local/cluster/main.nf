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

    output:
    path 'cohort_manifest.tsv', emit: manifest
    path 'cluster_profile.tsv', emit: profile

    script:
    def k_arg = params.cluster_k ? "--k ${params.cluster_k}" : "--distance-threshold ${params.cluster_distance_threshold}"
    """
    python -m pf_cnv.cluster --regions ${regions.join(' ')} \\
        ${k_arg} --linkage ${params.cluster_linkage} \\
        --min-callable-frac ${params.cluster_min_callable_frac} \\
        --out cohort_manifest.tsv --out-profile cluster_profile.tsv
    """
}
