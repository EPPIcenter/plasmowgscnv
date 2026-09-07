include { DELLY_REF; DELLY_EXCLUDE; DELLY_CALL; DELLY_SUMMARY; DELLY_COLLATE } from '../../../modules/local/delly/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_SVS   } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_TRANS } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_EVENTS } from '../../../modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_DELLY_BLOCKS } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELLY_STATUS } from '../../../modules/local/combine/main.nf'

/*
 * Delly structural-variant evidence (OPTIONAL). A secondary, translocation-focused line that
 * complements the coverage/het/faceaway callers: those are read-depth and allele-frequency based
 * and are blind to copy-neutral rearrangements (inversions, translocations), which Delly finds
 * via split-read + discordant-pair junctions. Restricted to Core, and every per-sample summary
 * carries an sWGA-artifact flag -- on flagged (or known-sWGA) samples the user ignores Delly, as
 * its discordant/split signal is swamped by phi29 chimeras. Never fed into the integrate
 * truth-table; it is a standalone report by design.
 */
workflow DELLY_SV {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path (Core/Subtelomeric/... classification -> non-Core exclude)
    genome_fnp        // path (reference FASTA; .fai derived)
    prep_manifest     // path (NO_PREP.txt sentinel when unlabelled)
    call_regions      // path -- call_regions.onebased.tsv, so blocks can name their target locus

    main:
    ch_orig_ref = Channel.value(tuple(
        file(genome_fnp, checkIfExists: true),
        file("${genome_fnp}.fai", checkIfExists: true),
    ))

    // Optionally build a Delly-local reference carrying every mitochondrion alias so a mixed-era
    // cohort runs in one pass (see DELLY_REF). DELLY_CALL must reuse these across ALL samples, so
    // they have to be value channels -- they already are, because every input to DELLY_REF and
    // DELLY_EXCLUDE is one, and a process whose inputs are all value channels emits value
    // channels. An explicit .first() here was therefore a no-op that only produced a warning.
    def auto_dual = params.delly_auto_dual_mito.toString().toBoolean()
    ch_ref = (auto_dual && params.delly_mito_aliases)
        ? DELLY_REF(ch_orig_ref).ref
        : ch_orig_ref

    // Exclude BED is built from the (possibly combined) reference's .fai, so BOTH mito names get
    // full-length exclude rows -- the appended duplicate mito must not be analysed either.
    ch_exclude = DELLY_EXCLUDE(
        file(regions_class_fnp, checkIfExists: true),
        ch_ref.map { _r, fai -> fai },
    ).exclude

    DELLY_CALL(ch_bams, ch_ref, ch_exclude)
    // call_regions lets each Delly block name the target locus it lands in, instead of the
    // locus-blind format it had before (pf_cnv.blockbed). Delly still never enters the truth
    // table -- this is about the blocks/ tree being readable with one convention.
    DELLY_SUMMARY(DELLY_CALL.out.bcf, call_regions)

    // One row per sample, ALWAYS -- `ok` or `no_call_timeout`. A timed-out sample emits no BCF and
    // so never reaches DELLY_SUMMARY; this is the file that keeps it visible, so "delly made no
    // call here" is something the user reads rather than infers from an absent row.
    COLLATE_DELLY_STATUS('delly_status.tsv', DELLY_CALL.out.status.collect())

    DELLY_COLLATE(
        DELLY_SUMMARY.out.summary.map { _sid, f -> f }.collect(),
        DELLY_SUMMARY.out.events.map  { _sid, f -> f }.collect(),
        prep_manifest,
    )

    // Fold the per-sample detail tables into one cohort file each (every row carries `sample`; the
    // BED carries `sample|...` in its name column). The per-sample delly_summary rows are already
    // folded into the cohort delly_summary.tsv by DELLY_COLLATE, so they are not re-combined here.
    COLLATE_DELLY_SVS('delly_svs.tsv',             DELLY_SUMMARY.out.svs.map            { _s, f -> f }.collect())
    COLLATE_DELLY_TRANS('delly_translocations.tsv', DELLY_SUMMARY.out.translocations.map { _s, f -> f }.collect())
    // GZIPPED: this is the every-record audit trail, so it is by far the largest thing the line
    // emits -- on a 2200-sample BND-only cohort it reached ~1 GB uncompressed, and an ALL-svtype
    // run is bigger still. COLLATE_TSV gzips whenever the output name ends in `.gz`. The other
    // delly tables stay plain: they are filtered down to trusted rows and are megabytes, not GB.
    COLLATE_DELLY_EVENTS('delly_events.tsv.gz',     DELLY_SUMMARY.out.events.map         { _s, f -> f }.collect())
    COLLATE_DELLY_BLOCKS('delly_blocks.bed',        DELLY_SUMMARY.out.bed.map            { _s, f -> f }.collect())

    emit:
    status         = COLLATE_DELLY_STATUS.out           // per-sample ok / no_call_* -> WARNINGS
    summary        = DELLY_COLLATE.out.summary          // cohort delly_summary.tsv (with QC flag)
    recurrent      = DELLY_COLLATE.out.recurrent        // recurrent (artifact) breakend loci
    per_sample     = DELLY_SUMMARY.out.summary          // per-sample summary rows
    translocations = DELLY_SUMMARY.out.translocations   // per-sample trusted BND
}
