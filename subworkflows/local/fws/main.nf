include { FWS } from '../../../modules/local/fws/main.nf'

/*
 * Fws within-host diversity -> monoclonality. Joint mpileup at the trusted SNP sites across the
 * whole cohort (population allele frequencies), then per-sample Fws. Emits fws.tsv and a
 * per-sample [sample, monoclonal, fws] channel used to gate hetblock (het-block VAF is only
 * valid on monoclonal samples). Requires trusted sites.
 */
workflow FWS_WF {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    genome_fnp       // path
    trusted_sites_fnp // path (required)
    call_regions_fnp  // path (CNV windows to exclude from Fws)

    main:
    ch_ref = Channel.value(tuple(
        file(genome_fnp, checkIfExists: true),
        file("${genome_fnp}.fai", checkIfExists: true),
    ))
    ch_trusted = Channel.value(file(trusted_sites_fnp, checkIfExists: true))
    ch_call_regions = Channel.value(file(call_regions_fnp, checkIfExists: true))

    // sort by sample id so mpileup column order matches the sids we pass to fws.py
    ch_sorted   = ch_bams.toSortedList { a, b -> a[0] <=> b[0] }
    ch_sids     = ch_sorted.map { rows -> rows.collect { it[0] } }
    ch_bam_list = ch_sorted.map { rows -> rows.collect { it[1] } }
    ch_bai_list = ch_sorted.map { rows -> rows.collect { it[2] } }

    FWS(ch_sids, ch_bam_list, ch_bai_list, ch_ref, ch_trusted, ch_call_regions)

    // per-sample monoclonality for gating hetblock
    ch_mono = FWS.out.fws
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.sample, (row.monoclonal ?: 'unknown'), (row.fws ?: '')) }

    emit:
    fws  = FWS.out.fws
    mono = ch_mono   // [ sample, monoclonal, fws ]
}
