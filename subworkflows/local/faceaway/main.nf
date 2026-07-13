include { BPCHECK  } from '../../../modules/local/bpcheck/main.nf'
include { FACEAWAY } from '../../../modules/local/faceaway/main.nf'

/*
 * Breakpoint read-pair evidence (stage 05 port). Validates the curated breakpoint assets
 * once, then computes faceaway / same-direction counts per sample.
 */
workflow FACEAWAY_EVIDENCE {

    take:
    ch_bams        // channel: [ sample_id, bam, bai ]
    tandem_fnp     // path
    dtd_fnp        // path

    main:
    ch_tandem = file(tandem_fnp, checkIfExists: true)
    ch_dtd    = file(dtd_fnp,    checkIfExists: true)

    // Fail fast if the breakpoint assets are malformed (catches the PfMDR1_dup_5 class).
    BPCHECK(ch_tandem, ch_dtd)

    FACEAWAY(ch_bams, ch_tandem, ch_dtd)

    emit:
    counts       = FACEAWAY.out.counts
    mate_landing = FACEAWAY.out.mate_landing
    bpcheck_log  = BPCHECK.out.log
}
