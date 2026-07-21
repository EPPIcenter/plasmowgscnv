include { BPCHECK  } from '../../../modules/local/bpcheck/main.nf'
include { FACEAWAY } from '../../../modules/local/faceaway/main.nf'
include { COLLATE_TSV as COLLATE_FACEAWAY     } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_MATE_LANDING } from '../../../modules/local/combine/main.nf'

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

    // Fold the per-sample faceaway TSVs into one cohort table (each row already carries `sample`).
    // The per-sample channel is still emitted below for INTEGRATE (which stages the files itself).
    COLLATE_FACEAWAY('faceaway.tsv', FACEAWAY.out.counts.map { _sid, f -> f }.collect())
    // mate_landing is optional (faceaway_emit_mate_landing); collect() on the empty channel simply
    // doesn't fire the combine, so no file is published when it is disabled.
    COLLATE_MATE_LANDING('mate_landing.tsv', FACEAWAY.out.mate_landing.map { _sid, f -> f }.collect())

    emit:
    counts       = FACEAWAY.out.counts
    mate_landing = FACEAWAY.out.mate_landing
    bpcheck_log  = BPCHECK.out.log
    combined     = COLLATE_FACEAWAY.out
}
