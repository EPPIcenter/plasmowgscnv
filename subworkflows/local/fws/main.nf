include { FWS_SHARD_SITES; FWS_MPILEUP; FWS_MPILEUP_TILE; FWS_MERGE_TILES; FWS_COMPUTE } from '../../../modules/local/fws/main.nf'

/*
 * Fws for every sample, to find the monoclonal ones. Allele counts at the trusted sites are collected over
 * the whole cohort, split into pieces (see modules/local/fws/main.nf).
 *
 * With --fws_meta_fnp, each sample is compared with its own population instead of the whole cohort.
 */

// Check the population table before the mpileup, which can take hours. pf_cnv.fws repeats these checks, but
// only after the mpileup.
def check_fws_meta(meta, sids) {
    def lines = meta.readLines()
    def cols  = lines ? lines[0].replace('\uFEFF', '').split('\t', -1).collect { c -> c.trim() } : []
    def gone  = [params.fws_sample_col, params.fws_group_col].findAll { c -> !(c in cols) }
    if( gone ) {
        error "--fws_meta_fnp ${meta}: no column ${gone.join(', ')} (found: ${cols.join(', ')}). " +
              "Set --fws_sample_col / --fws_group_col."
    }
    def at  = cols.indexOf(params.fws_sample_col)
    def ids = lines.drop(1).collect { l -> def f = l.split('\t', -1); at < f.size() ? f[at].trim() : '' }.toSet()
    if( !sids.any { s -> s in ids } ) {
        error "--fws_meta_fnp ${meta}: column '${params.fws_sample_col}' matches none of the " +
              "${sids.size()} samples in this run (e.g. '${sids[0]}')"
    }
}

workflow FWS_WF {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    genome_fnp       // path
    trusted_sites_fnp // path (required)
    call_regions_fnp  // path (CNV windows to exclude from Fws)
    meta_fnp          // path or null (sample -> population group; null = one pooled population)

    main:
    ch_ref = Channel.value(tuple(
        file(genome_fnp, checkIfExists: true),
        file("${genome_fnp}.fai", checkIfExists: true),
    ))
    ch_trusted = Channel.value(file(trusted_sites_fnp, checkIfExists: true))
    ch_call_regions = Channel.value(file(call_regions_fnp, checkIfExists: true))

    // Sort by sample, so that the mpileup columns match the sample list.
    ch_sorted   = ch_bams.toSortedList { a, b -> a[0] <=> b[0] }
    def meta    = meta_fnp ? file(meta_fnp, checkIfExists: true) : null
    ch_meta     = channel.value(meta ?: file("${projectDir}/etc/NO_FWS_META.txt"))
    ch_sids     = ch_sorted.map { rows ->
        def sids = rows.collect { it[0] }
        if( meta ) { check_fws_meta(meta, sids) }
        sids
    }
    ch_bam_list = ch_sorted.map { rows -> rows.collect { it[1] } }
    ch_bai_list = ch_sorted.map { rows -> rows.collect { it[2] } }

    ch_shards = FWS_SHARD_SITES(ch_trusted).shards.flatten()

    // groups of at most fws_bam_batch BAMs, or a fixed number of groups
    def n_grp     = params.fws_bam_shards.toInteger()
    def bam_batch = params.fws_bam_batch.toInteger()
    if( bam_batch > 0 || n_grp > 1 ) {
        // One mpileup per region piece and BAM group, to limit open files. Groups keep the sorted order.
        ch_shard_list = ch_shards.toList()   // value list: `each` fans every group over all shards
        ch_groups = ch_sorted.flatMap { rows ->
            def n = rows.size()
            def csize
            if( bam_batch > 0 ) {
                csize = bam_batch < n ? bam_batch : n         // <= bam_batch bams per group
            }
            else {
                def g = n_grp < n ? n_grp : n
                csize = (n + g - 1).intdiv(g)                 // ceil(n/g), integer-only
            }
            def tiles = []
            rows.collate(csize).eachWithIndex { chunk, i ->
                tiles << tuple(i.toString().padLeft(4, '0'),
                               chunk.collect { it[0] },   // sample ids (column order)
                               chunk.collect { it[1] },   // bams
                               chunk.collect { it[2] })   // bais
            }
            tiles
        }
        ch_tiles = FWS_MPILEUP_TILE(ch_groups, ch_ref, ch_shard_list).tile
        ch_ad    = FWS_MERGE_TILES(ch_sids, ch_tiles.collect()).ad
    }
    else {
        // One mpileup per region piece, over every BAM.
        ch_ad = FWS_MPILEUP(ch_bam_list, ch_bai_list, ch_ref, ch_shards).ad
    }

    FWS_COMPUTE(ch_sids, ch_ad.collect(), ch_call_regions, ch_meta)

    ch_mono = FWS_COMPUTE.out.fws
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.sample, (row.monoclonal ?: 'unknown'), (row.fws ?: '')) }

    emit:
    fws  = FWS_COMPUTE.out.fws
    mono = ch_mono   // [ sample, monoclonal, fws ]
    status = FWS_COMPUTE.out.status   // per-sample status for WARNINGS; empty without meta_fnp
}
