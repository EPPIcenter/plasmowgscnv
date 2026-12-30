include { DELLY_REF; DELLY_EXCLUDE; DELLY_CALL; DELLY_SUMMARY; DELLY_COLLATE } from '../../../modules/local/delly/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_SVS   } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_TRANS } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_EVENTS } from '../../../modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_DELLY_BLOCKS } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_STATUS } from '../../../modules/local/combine/main.nf'

/*
 * Optional structural-variant report with Delly. It finds rearrangements that do not change copy number,
 * which the depth lines cannot see. Core genome only; no call depends on it. See docs/DELLY.md.
 */
workflow DELLY_SV {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path (Core/Subtelomeric/... classification -> non-Core exclude)
    genome_fnp        // path (reference FASTA; .fai derived)
    prep_manifest     // path (NO_PREP.txt when not supplied)
    call_regions      // path -- call_regions.onebased.tsv, so blocks can name their target locus

    main:
    ch_orig_ref = Channel.value(tuple(
        file(genome_fnp, checkIfExists: true),
        file("${genome_fnp}.fai", checkIfExists: true),
    ))

    // add both mitochondrion names to a copy of the reference (see DELLY_REF)
    def auto_dual = params.delly_auto_dual_mito.toString().toBoolean()
    ch_ref = (auto_dual && params.delly_mito_aliases)
        ? DELLY_REF(ch_orig_ref).ref
        : ch_orig_ref

    // built from the reference Delly will use, so that both mitochondrion names are skipped
    ch_exclude = DELLY_EXCLUDE(
        file(regions_class_fnp, checkIfExists: true),
        ch_ref.map { _r, fai -> fai },
    ).exclude

    DELLY_CALL(ch_bams, ch_ref, ch_exclude)
    DELLY_SUMMARY(DELLY_CALL.out.bcf, call_regions)

    // one row per sample, including those Delly could not finish
    COLLATE_DELLY_STATUS('delly_status.tsv', DELLY_CALL.out.status.collect())

    DELLY_COLLATE(
        DELLY_SUMMARY.out.summary.map { _sid, f -> f }.collect(),
        DELLY_SUMMARY.out.events.map  { _sid, f -> f }.collect(),
        prep_manifest,
    )

    // combine the per-sample tables into one file each
    COLLATE_DELLY_SVS('delly_svs.tsv',             DELLY_SUMMARY.out.svs.map            { _s, f -> f }.collect())
    COLLATE_DELLY_TRANS('delly_translocations.tsv', DELLY_SUMMARY.out.translocations.map { _s, f -> f }.collect())
    // every record, so this one can be very large
    COLLATE_DELLY_EVENTS('delly_events.tsv.gz',     DELLY_SUMMARY.out.events.map         { _s, f -> f }.collect())
    COLLATE_DELLY_BLOCKS('delly_blocks.bed',        DELLY_SUMMARY.out.bed.map            { _s, f -> f }.collect())

    emit:
    status         = COLLATE_DELLY_STATUS.out           // per-sample ok / no_call_* -> WARNINGS
    summary        = DELLY_COLLATE.out.summary          // cohort delly_summary.tsv (with QC flag)
    recurrent      = DELLY_COLLATE.out.recurrent        // recurrent (artifact) breakend loci
    per_sample     = DELLY_SUMMARY.out.summary          // per-sample summary rows
    translocations = DELLY_SUMMARY.out.translocations   // per-sample trusted BND
}
