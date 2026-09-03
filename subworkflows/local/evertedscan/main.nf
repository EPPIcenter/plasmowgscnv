include { EVERTEDSCAN } from '../../../modules/local/evertedscan/main.nf'
include { COLLATE_TSV as COLLATE_EVERTED } from '../../../modules/local/combine/main.nf'

/*
 * De-novo everted junction discovery. Consumes the SHARED block BEDs (any subset of
 * covscan / covscan_discovery / naivecov / gcnv -- they all carry the `sample|gene|type|...`
 * name schema, so the scanner filters and merges them itself) and emits one cohort table.
 */
workflow EVERTEDSCAN_WF {

    take:
    ch_bams             // channel: [ sample_id, bam, bai ]
    ch_blocks           // channel: collected list of block BED files
    ch_covscan_samples  // channel: covscan_samples.tsv (coverage_class), or the empty file
    blacklist_fnp       // path
    tandem_fnp          // path: curated breakpoints, for the known/novel annotation
    paralog_fnp         // path: paralog_genes.bed -- the collapsed-paralog rejection
    gff_fnp             // path or null: GFF3 for the anchor_context annotation (optional)

    main:
    ch_bl = blacklist_fnp
        ? file(blacklist_fnp, checkIfExists: true)
        : file(params.empty_file_fnp)

    EVERTEDSCAN(ch_bams, ch_blocks, ch_covscan_samples, ch_bl,
                file(tandem_fnp, checkIfExists: true),
                file(paralog_fnp, checkIfExists: true),
                gff_fnp ? file(gff_fnp, checkIfExists: true) : file(params.empty_file_fnp))

    // Each row already carries `sample`, so one cohort table is the useful artefact.
    COLLATE_EVERTED('everted_junctions.tsv',
                    EVERTEDSCAN.out.junctions.map { _sid, f -> f }.collect())

    emit:
    junctions = EVERTEDSCAN.out.junctions
    combined  = COLLATE_EVERTED.out
}
