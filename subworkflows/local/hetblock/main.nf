include { HETBLOCK } from '../../../modules/local/hetblock/main.nf'
include { COLLATE_TSV as COLLATE_HET_SUMMARY  } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_HET_SITES    } from '../../../modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_HET_BLOCK     } from '../../../modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_HET_BLOCK_SUB } from '../../../modules/local/combine/main.nf'

/*
 * For each sample and region, find heterozygous SNPs, drop likely artifacts, and report blocks of them.
 * Works without a known breakpoint, so it can support new duplications.
 */
workflow HET_EVIDENCE {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    call_regions_fnp // path to call_regions.onebased.tsv
    genome_fnp       // path to reference FASTA (with .fai beside it)
    ch_mono          // channel: [ sample_id, monoclonal, fws ] (monoclonality gate)

    main:
    ch_ref = Channel.value(
        tuple(file(genome_fnp, checkIfExists: true), file("${genome_fnp}.fai", checkIfExists: true))
    )
    // With het_denovo, the trusted sites are used only for Fws.
    ch_trusted   = (params.het_trusted_sites_fnp && !params.het_denovo)
        ? Channel.value(file(params.het_trusted_sites_fnp, checkIfExists: true))
        : Channel.value(file("${projectDir}/etc/NO_TRUSTED_SITES.txt"))
    ch_blacklist = params.het_artifact_blacklist_fnp
        ? Channel.value(file(params.het_artifact_blacklist_fnp, checkIfExists: true))
        : Channel.value(file("${projectDir}/etc/NO_BLACKLIST.txt"))

    // One task per sample and region. Extra regions are read as evidence only and are not call regions.
    ch_extra_regions = params.extra_regions_fnp
        ? Channel.fromPath(params.extra_regions_fnp, checkIfExists: true)
        : Channel.empty()

    ch_regions = Channel
        .fromPath(call_regions_fnp, checkIfExists: true)
        .mix(ch_extra_regions)
        .splitCsv(header: true, sep: '\t')
        // in extra_regions, `lines` names the lines that use a row; call_regions has no such column
        .filter { row -> !row.lines?.trim() ||
                         row.lines.split(',').collect { it.trim() }.contains('hetblock') }
        // a region can set its own bridge_gap
        .map { row -> tuple(row.gene, row.chrom, row.call_start as int, row.call_end as int,
                            row.gene_start as int, row.gene_end as int,
                            (row.bridge_gap ?: '').toString().trim()
                                ? row.bridge_gap as int : params.het_bridge_gap as int) }

    // Add each sample's monoclonal status. Use combine(by: 0) here: join() would keep only one region per
    // sample.
    ch_jobs = ch_bams.combine(ch_regions)              // [ sid, bam, bai, gene, chrom, start, end, gstart, gend, bridge_gap ]
        .map { row -> tuple(row[0], row) }             // key by sid
        .combine(ch_mono, by: 0)                       // [ sid, row, monoclonal, fws ] (one-to-many)
        .map { sid, row, mono, fws -> row + [mono, fws] }  // append mono + fws

    HETBLOCK(ch_jobs, ch_ref, ch_trusted, ch_blacklist)

    COLLATE_HET_SUMMARY('het_summary.tsv',    HETBLOCK.out.summary.map { _s, _g, f -> f }.collect())
    COLLATE_HET_SITES('het_sites.tsv.gz',     HETBLOCK.out.sites.map   { _s, _g, f -> f }.collect())
    COLLATE_HET_BLOCK('het_blocks.bed',       HETBLOCK.out.block.map   { _s, _g, f -> f }.collect())
    COLLATE_HET_BLOCK_SUB('het_blocks.subthreshold.bed', HETBLOCK.out.block_sub.map { _s, _g, f -> f }.collect())

    emit:
    // one file for the cohort; integrate uses this instead of one file per sample
    combined = COLLATE_HET_SUMMARY.out
    summary = HETBLOCK.out.summary
    sites   = HETBLOCK.out.sites
    block   = HETBLOCK.out.block
}
