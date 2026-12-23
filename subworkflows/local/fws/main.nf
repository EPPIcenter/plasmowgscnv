include { FWS_SHARD_SITES; FWS_MPILEUP; FWS_MPILEUP_TILE; FWS_MERGE_TILES; FWS_COMPUTE } from '../../../modules/local/fws/main.nf'

/*
 * Fws within-host diversity -> monoclonality. Joint mpileup at the trusted SNP sites across the
 * whole cohort (population allele frequencies), then per-sample Fws. Emits fws.tsv and a
 * per-sample [sample, monoclonal, fws] channel used to gate hetblock (het-block VAF is only
 * valid on monoclonal samples). Requires trusted sites.
 *
 * The mpileup is sharded by region (fws_region_batch sites/shard, or a fixed fws_shards count):
 * split the trusted BED, run mpileup per shard in parallel, concatenate the partial AD tables, then
 * compute Fws once. Large cohorts additionally split the bam list into groups (fws_bam_batch bams/
 * group, or a fixed fws_bam_shards count) and outer-join the per-group tiles. Every shard/group uses
 * the same sorted bam order so the AD columns align positionally with the sorted sids.
 *
 * With --fws_meta_fnp, Fws is computed within each population group instead of over the whole cohort
 * (FWS_COMPUTE only; the mpileup is unaffected) and a per-sample status table feeds WARNINGS.
 */

// Fail on a bad metadata table before the mpileup, which takes hours on a large cohort. pf_cnv.fws
// repeats these checks, but it only runs once every mpileup is done.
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

    // sort by sample id so mpileup column order matches the sids we pass to fws.py.
    // toSortedList + map yield value channels, so the same bam list broadcasts to every shard.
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

    // split trusted sites into region shards
    ch_shards = FWS_SHARD_SITES(ch_trusted).shards.flatten()

    // Bam grouping: a SIZE cap (fws_bam_batch, preferred) or a fixed COUNT (fws_bam_shards).
    def n_grp     = params.fws_bam_shards.toInteger()
    def bam_batch = params.fws_bam_batch.toInteger()
    if( bam_batch > 0 || n_grp > 1 ) {
        // Large-cohort mode: also split the sorted bam list into contiguous groups and run one
        // mpileup per (region shard x bam group), capping open handles to ~group_size*n_shards
        // (see fws-nfs memory). Groups discover ALTs independently, so the tiles are OUTER-JOINED by
        // FWS_MERGE_TILES -- faithful to the un-split table, so Fws is unchanged. Contiguous chunks of
        // the sorted rows mean the groups' concatenation preserves the global sorted sample order.
        // With fws_bam_batch a cohort <= batch yields ONE group (degenerate but correct: the merge of
        // a single group per shard needs no cross-fill and just drops <*>).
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
        // Classic mode: one joint mpileup over the whole cohort per shard; the tables concatenate.
        ch_ad = FWS_MPILEUP(ch_bam_list, ch_bai_list, ch_ref, ch_shards).ad
    }

    // reduce: compute Fws once over the whole cohort. Classic mode passes the per-shard tables
    // (concatenated in FWS_COMPUTE); split mode passes the single already-merged table.
    FWS_COMPUTE(ch_sids, ch_ad.collect(), ch_call_regions, ch_meta)

    // per-sample monoclonality for gating hetblock
    ch_mono = FWS_COMPUTE.out.fws
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.sample, (row.monoclonal ?: 'unknown'), (row.fws ?: '')) }

    emit:
    fws  = FWS_COMPUTE.out.fws
    mono = ch_mono   // [ sample, monoclonal, fws ]
    status = FWS_COMPUTE.out.status   // per-sample status for WARNINGS; empty without meta_fnp
}
