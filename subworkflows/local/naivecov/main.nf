include { MAKE_COV_WINDOWS; NAIVECOV_MOSDEPTH; NAIVECOV } from '../../../modules/local/naivecov/main.nf'

/*
 * Naive coverage-ratio CNV evidence. A transparent complement to gCNV: a sustained block of
 * elevated (dup) or depleted (del) windows over a gene's broad window, normalised per-sample by
 * chromosome median then per-window by the within-cohort median. Broad windows capture novel
 * events; concordance with het/gCNV (integrate) separates real blocks from sWGA noise.
 */
workflow NAIVECOV_WF {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path
    call_regions_fnp  // path
    genome_fnp        // path (for .fai)

    main:
    ch_ref = Channel.value(tuple(
        file(genome_fnp, checkIfExists: true),
        file("${genome_fnp}.fai", checkIfExists: true),
    ))
    ch_call_regions = Channel.value(file(call_regions_fnp, checkIfExists: true))
    ch_manifest = params.cohort_manifest_fnp
        ? Channel.value(file(params.cohort_manifest_fnp, checkIfExists: true))
        : Channel.value(file("${projectDir}/etc/NO_MANIFEST.txt"))

    ch_windows = MAKE_COV_WINDOWS(
        file(regions_class_fnp, checkIfExists: true), ch_call_regions, ch_ref
    ).windows

    ch_regions = NAIVECOV_MOSDEPTH(ch_bams, ch_windows).regions
    NAIVECOV(ch_regions.collect(), ch_call_regions, ch_manifest)

    emit:
    summary = NAIVECOV.out.summary
    windows = NAIVECOV.out.windows
    blocks  = NAIVECOV.out.blocks
    ratios  = NAIVECOV.out.ratios
}
