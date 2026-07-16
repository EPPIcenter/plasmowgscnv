include { FWS_SHARD_SITES; FWS_MPILEUP; FWS_COMPUTE } from '../../../modules/local/fws/main.nf'

/*
 * Fws within-host diversity -> monoclonality. Joint mpileup at the trusted SNP sites across the
 * whole cohort (population allele frequencies), then per-sample Fws. Emits fws.tsv and a
 * per-sample [sample, monoclonal, fws] channel used to gate hetblock (het-block VAF is only
 * valid on monoclonal samples). Requires trusted sites.
 *
 * The mpileup is sharded by region (params.fws_shards): split the trusted BED, run mpileup per
 * shard in parallel, concatenate the partial AD tables, then compute Fws once. Every shard uses
 * the same sorted bam list so the AD columns align positionally with the sorted sids.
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

    // sort by sample id so mpileup column order matches the sids we pass to fws.py.
    // toSortedList + map yield value channels, so the same bam list broadcasts to every shard.
    ch_sorted   = ch_bams.toSortedList { a, b -> a[0] <=> b[0] }
    ch_sids     = ch_sorted.map { rows -> rows.collect { it[0] } }
    ch_bam_list = ch_sorted.map { rows -> rows.collect { it[1] } }
    ch_bai_list = ch_sorted.map { rows -> rows.collect { it[2] } }

    // split trusted sites into shards, fan out one mpileup per shard
    ch_shards = FWS_SHARD_SITES(ch_trusted).shards.flatten()
    ch_ad     = FWS_MPILEUP(ch_bam_list, ch_bai_list, ch_ref, ch_shards).ad

    // reduce: concatenate the partial AD tables and compute Fws once over the whole cohort
    FWS_COMPUTE(ch_sids, ch_ad.collect(), ch_call_regions)

    // per-sample monoclonality for gating hetblock
    ch_mono = FWS_COMPUTE.out.fws
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.sample, (row.monoclonal ?: 'unknown'), (row.fws ?: '')) }

    emit:
    fws  = FWS_COMPUTE.out.fws
    mono = ch_mono   // [ sample, monoclonal, fws ]
}
