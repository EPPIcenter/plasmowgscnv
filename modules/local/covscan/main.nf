/*
 * Sliding-window coverage CNV scan -- a model-free evidence line alongside gCNV.
 *
 * Owns its coverage rather than sharing COVERAGE_CLUSTER's: clustering wants windows large enough
 * for a stable bias profile (10 kb) and covscan wants them small enough to place a breakpoint
 * (500 bp), and one setting cannot serve both. The cost is a second mosdepth pass, which is the
 * cheapest thing in the pipeline.
 *
 * Two passes, because one window size cannot serve discovery and per-locus sensitivity: at
 * 20 tiles CRT recall was 68% and GCH1 3% with genome-wide FP under 1%; at 8 tiles they were 86%
 * and 24% but specificity fell. The coarse pass scans the genome, the fine pass rescans the call
 * regions only, and the locus table carries both verdicts.
 */

process COVSCAN_WINDOWS {
    tag 'covscan_windows'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path regions_class

    output:
    path 'covscan_windows.bed', emit: windows

    script:
    def contigs = params.target_contigs.join(',')
    """
    python -m pf_cnv.exclude --regions ${regions_class} --mode core \\
        --contigs ${contigs} --window ${params.covscan_window_size} \\
        --min-tile ${params.covscan_min_tile} --out covscan_windows.bed
    """
}

process COVSCAN_MOSDEPTH {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    // Off by default -- one file per sample, and at 500 bp that is ~42k rows each.
    publishDir "${params.outdir}/covscan/mosdepth", mode: params.publish_dir_mode,
               enabled: params.publish_covscan_mosdepth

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

process COVSCAN {
    tag 'covscan'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/covscan", mode: params.publish_dir_mode

    input:
    path regions, stageAs: 'cov/*'
    path control_bed
    path call_regions
    path cohort_manifest

    output:
    path 'covscan_segments.bed',  emit: segments
    path 'covscan_loci.tsv',      emit: loci
    path 'covscan_samples.tsv',   emit: samples
    path 'covscan_coverage_class.tsv', emit: covclass

    script:
    // Nulls are built per prep group. Coverage bias is a property of the library prep, so a cohort
    // mixing preps has no single meaningful null -- pooling the 5-prep global cohort made prep
    // membership the dominant signal and the scan fired on it (26-48% FP per locus, 171 segments
    // per sample). Split by group that fell to under 1% and 3 segments per sample.
    def manifest = cohort_manifest.name != 'NO_MANIFEST.txt' ? "--cohort-manifest ${cohort_manifest}" : ''
    """
    python -m pf_cnv.covscan --regions cov \\
        --control-bed ${control_bed} \\
        --call-regions ${call_regions} \\
        ${manifest} \\
        --tiles ${params.covscan_tiles} --min-span ${params.covscan_min_span} \\
        --fine-tiles ${params.covscan_fine_tiles} --fine-min-span ${params.covscan_fine_min_span} \\
        --fine-pad ${params.covscan_fine_pad} \\
        --z-call ${params.covscan_z_call} \\
        --ref-max-disp ${params.covscan_ref_max_disp} \\
        --ref-min-frac ${params.covscan_ref_min_frac} \\
        --ref-min-n ${params.covscan_ref_min_n} \\
        --control-max-disp ${params.covscan_control_max_disp} \\
        --min-group-n ${params.covscan_min_group_n} \\
        --swga-autocorr-hi ${params.covscan_swga_autocorr_hi} \\
        --swga-autocorr-lo ${params.covscan_swga_autocorr_lo} \\
        --subtelo-terminal-bp ${params.covscan_subtelo_terminal_bp} \\
        --subtelo-z-degraded ${params.covscan_subtelo_z_degraded} \\
        --out-prefix covscan
    """
}
