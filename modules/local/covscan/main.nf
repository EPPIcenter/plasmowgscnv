/*
 * Read-depth CNV scan that needs no trained model.
 *
 * Runs mosdepth itself, because it needs smaller windows than the clustering does. A coarse pass covers the
 * genome and a fine pass covers the call regions. See docs/COVSCAN.md.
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
        ${params.covscan_window_step ? "--step ${params.covscan_window_step}" : ''} \\
        --min-tile ${params.covscan_min_tile} --out covscan_windows.bed
    """
}

process COVSCAN_MOSDEPTH {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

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
    publishDir "${params.outdir}/blocks/covscan", mode: params.publish_dir_mode,
               pattern: 'covscan_blocks.bed'
    publishDir "${params.outdir}/blocks/covscan_discovery", mode: params.publish_dir_mode,
               pattern: 'covscan_discovery_blocks.bed'
    // Discovered loci describe the cohort rather than one sample and gene, so integrate does not use them.
    // They are published beside the calls for review.
    publishDir "${params.outdir}/integrate", mode: params.publish_dir_mode,
               pattern: 'covscan_discovered*.tsv'

    input:
    path regions, stageAs: 'cov/*'
    path control_bed
    path call_regions
    path extra_regions
    path footprints
    path neutral_samples
    path paralogs
    path artifact_blacklist
    path cohort_manifest
    tuple path(ref), path(fai)

    output:
    path 'covscan_segments.bed',  emit: segments
    // the same segments in the format shared by all of blocks/
    path 'covscan_blocks.bed',    emit: blocks
    path 'covscan_discovery_blocks.bed', emit: discovery_blocks
    path 'covscan_loci.tsv',      emit: loci
    path 'covscan_samples.tsv',   emit: samples
    path 'covscan_coverage_class.tsv', emit: covclass
    path 'covscan_track.tsv.gz', emit: track, optional: true
    path 'covscan_discovered.tsv', emit: discovered, optional: true
    // one row per discovered locus and carrier, with the strength of the signal
    path 'covscan_discovered_carriers.tsv', emit: discovered_carriers, optional: true

    script:
    // Samples are compared within their group, because coverage bias comes from the library prep.
    def manifest = cohort_manifest.name != 'NO_MANIFEST.txt' ? "--cohort-manifest ${cohort_manifest}" : ''
    // Without --footprints, covscan does not write covscan_loci.tsv, which this process requires.
    def disc = params.covscan_discover ? '--discover' : ''
    def par = paralogs.name != 'NO_PARALOGS.txt' ? "--paralog-bed ${paralogs}" : ''
    // extra regions whose `lines` column names covscan; scored, but not call regions
    def xreg = extra_regions.name != 'NO_EXTRA_REGIONS.txt' ? "--extra-regions ${extra_regions}" : ''
    // known CNV-negative samples, preferred as references
    def neu = neutral_samples.name != 'NO_NEUTRALS.txt' ? "--neutral-samples ${neutral_samples}" : ''
    // known artifacts: dropped from discovery, or only flagged with covscan_keep_blacklisted
    def bl = ''
    if (artifact_blacklist.name != 'NO_BLACKLIST.txt') {
        bl = "--artifact-blacklist ${artifact_blacklist}"
        if (params.covscan_keep_blacklisted) { bl += ' --keep-blacklisted' }
    }
    // the call regions by default, or a BED, or the whole genome
    def trk = params.covscan_emit_track
        ? '--emit-track' + (params.covscan_emit_track_bed_fnp
            ? " --emit-track-bed ${file(params.covscan_emit_track_bed_fnp, checkIfExists: true)}"
            : (params.covscan_emit_track_genome ? ' --emit-track-genome' : ''))
        : ''
    def dsc = (params.covscan_discover_scales ? " --discover-scales ${params.covscan_discover_scales}" : '') +
              " --discover-annulus-frac ${params.covscan_discover_annulus_frac}" +
              " --discover-dedupe-frac ${params.covscan_discover_dedupe_frac}" +
              " --discover-min-concordance ${params.covscan_discover_min_concordance}" +
              (params.covscan_discover_tiles ? " --discover-tiles ${params.covscan_discover_tiles}" : '') +
              (params.covscan_discover_min_span ? " --discover-min-span ${params.covscan_discover_min_span}" : '')
    def gc = params.covscan_gc_correct && ref.name != 'NO_GENOME.txt'
        ? "--gc-fasta ${ref} --gc-bins ${params.covscan_gc_bins} " +
          "--gc-min-bin ${params.covscan_gc_min_bin}" +
          (params.covscan_gc_fit_controls ? ' --gc-fit-controls' : '')
        : ''
    """
    python -m pf_cnv.covscan --regions cov ${disc} ${trk} \\
        --control-bed ${control_bed} \\
        --call-regions ${call_regions} ${xreg} ${neu} \\
        --footprints ${footprints} ${par} \\
        ${manifest} \\
        --window-size ${params.covscan_window_size} \\
        ${params.covscan_window_step ? "--window-step ${params.covscan_window_step}" : ''} \\
        --smoother ${params.covscan_smoother} \\
        ${params.covscan_discover_smoother ? "--discover-smoother ${params.covscan_discover_smoother}" : ''} \\
        --tiles ${params.covscan_tiles} --min-span ${params.covscan_min_span} \\
        --fine-tiles ${params.covscan_fine_tiles} --fine-min-span ${params.covscan_fine_min_span} \\
        --fine-pad ${params.covscan_fine_pad} \\
        --z-call ${params.covscan_z_call} \\
        --ref-max-disp ${params.covscan_ref_max_disp} \\
        --ref-min-frac ${params.covscan_ref_min_frac} \\
        --ref-min-n ${params.covscan_ref_min_n} \\
        --control-max-disp ${params.covscan_control_max_disp} \\
        --min-group-n ${params.covscan_min_group_n} \\
        --null-full-n ${params.covscan_null_full_n} \\
        --null-provisional-n ${params.covscan_null_provisional_n} \\
        --qc-max-disp ${params.covscan_qc_max_disp} \\
        --qc-marginal-disp ${params.covscan_qc_marginal_disp} \\
        --qc-outlier-z ${params.covscan_qc_outlier_z} \\
        --min-callable-frac ${params.covscan_min_callable_frac} \\
        --min-window-depth ${params.covscan_min_window_depth} \\
        --overlap-stride ${params.covscan_overlap_stride} \\
        ${params.covscan_depth_null ? '' : '--no-depth-null'} \\
        --depth-bins ${params.covscan_depth_bins} \\
        ${params.covscan_depth_weight ? '--depth-weight' : ''} \\
        --depth-weight-cap ${params.covscan_depth_weight_cap} \\
        ${params.covscan_empirical_dup_level ? '--empirical-dup-level' : ''} \\
        --dup-level-min-n ${params.covscan_dup_level_min_n} \\
        --dup-l2r ${params.covscan_dup_l2r} \\
        --z-below-dup ${params.covscan_z_below_dup} \\
        --min-headroom ${params.covscan_min_headroom} \\
        --svd-mode ${params.covscan_svd_mode} \\
        --svd-k ${params.covscan_svd_k} \\
        --discover-bin ${params.covscan_discover_bin} \\
        --discover-bounds-tol ${params.covscan_discover_bounds_tol} \\
        --discover-min-frac ${params.covscan_discover_min_frac} \\
        --novel-tol ${params.covscan_novel_tol} \\
        --segment-del-telomere-dist ${params.covscan_segment_del_telomere_dist} \\
        ${bl} \\
        ${params.covscan_rescue_small ? '--rescue-small' : '--no-rescue-small'} \\
        --rescue-min-similarity ${params.covscan_rescue_min_similarity} \\
        --rescue-min-donor-ref ${params.covscan_rescue_min_donor_ref} \\
        --rescue-weight-cap ${params.covscan_rescue_weight_cap} \\
        --swga-autocorr-hi ${params.covscan_swga_autocorr_hi} \\
        --swga-autocorr-lo ${params.covscan_swga_autocorr_lo} \\
        --subtelo-terminal-bp ${params.covscan_subtelo_terminal_bp} \\
        --subtelo-z-degraded ${params.covscan_subtelo_z_degraded} \\
        --ploidy ${params.covscan_ploidy} \\
        --max-window-gap ${params.covscan_max_window_gap} \\
        --zero-floor-ratio ${params.covscan_zero_floor_ratio} \\
        --depth-pseudocount ${params.covscan_depth_pseudocount} \\
        --segment-gene-tol ${params.covscan_segment_gene_tol} \\
        --segment-del-reach ${params.covscan_segment_del_reach} \\
        --segment-del-depth-frac ${params.covscan_segment_del_depth_frac} \\
        --segment-del-min-windows ${params.covscan_segment_del_min_windows} \\
        --segment-del-gap-z ${params.covscan_segment_del_gap_z} \\
        ${params.covscan_median_callable ? '--median-callable' : '--no-median-callable'} \\
        ${gc} ${dsc} \\
        --out-prefix covscan
    """
}
