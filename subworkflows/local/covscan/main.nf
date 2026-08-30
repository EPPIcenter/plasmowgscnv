include { COVSCAN_WINDOWS; COVSCAN_MOSDEPTH; COVSCAN } from '../../../modules/local/covscan/main.nf'

/*
 * Coverage-scan evidence line: mosdepth over small fixed core windows -> per-prep-group null ->
 * sliding-window z -> called segments, a per-locus table, and per-sample QC (dispersion plus
 * subtelomeric integrity). Emits the locus table for integrate and the sample table for QC.
 */
workflow COVSCAN_WF {

    take:
    ch_bams           // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path
    control_bed       // path
    call_regions      // path
    cohort_manifest   // path (NO_MANIFEST.txt sentinel when not supplied)

    main:
    // no .first(): every input is a value channel, so the output already is one (and .first()
    // on a value channel warns)
    ch_windows = COVSCAN_WINDOWS(file(regions_class_fnp, checkIfExists: true)).windows
    ch_regions = COVSCAN_MOSDEPTH(ch_bams, ch_windows).regions
    COVSCAN(ch_regions.collect(), control_bed, call_regions, cohort_manifest)

    emit:
    segments = COVSCAN.out.segments
    loci     = COVSCAN.out.loci
    samples  = COVSCAN.out.samples
    covclass = COVSCAN.out.covclass
}
