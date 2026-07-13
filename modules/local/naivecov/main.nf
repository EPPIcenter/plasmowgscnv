/*
 * Naive coverage-ratio CNV test (a transparent complement to GATK gCNV). Tile a broad window
 * per gene + core tiles, mosdepth per sample, then normalise per-sample by chromosome median and
 * per-window by the within-cluster median.
 */

process MAKE_COV_WINDOWS {
    tag 'cov_windows'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path regions_class
    path call_regions
    tuple path(ref), path(fai)

    output:
    path 'cov_windows.bed', emit: windows

    script:
    def contigs = params.target_contigs.join(',')
    """
    python -m pf_cnv.exclude --regions ${regions_class} --mode core \\
        --contigs ${contigs} --window ${params.naivecov_core_window} --out core.bed
    python -m pf_cnv.naivecov windows --call-regions ${call_regions} --fai ${fai} \\
        --flank ${params.naivecov_flank} --tile ${params.naivecov_tile} --step ${params.naivecov_step} \\
        --core-bed core.bed --out cov_windows.bed
    """
}

process NAIVECOV_MOSDEPTH {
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

process NAIVECOV {
    tag 'naive_coverage'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/naivecov", mode: params.publish_dir_mode

    input:
    path regions
    path call_regions
    path manifest

    output:
    path 'naivecov_windows.tsv',  emit: windows
    path 'naivecov_summary.tsv',  emit: summary

    script:
    def manifest_arg = manifest.name != 'NO_MANIFEST.txt' ? "--manifest ${manifest}" : ''
    """
    python -m pf_cnv.naivecov profile --regions ${regions.join(' ')} \\
        ${manifest_arg} --call-regions ${call_regions} \\
        --dup-threshold ${params.naivecov_dup_threshold} --del-threshold ${params.naivecov_del_threshold} \\
        --min-block-windows ${params.naivecov_min_block_windows} \\
        --out-windows naivecov_windows.tsv --out-summary naivecov_summary.tsv
    """
}
