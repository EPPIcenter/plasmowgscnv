include { HETBLOCK } from '../../../modules/local/hetblock/main.nf'

/*
 * Heterozygosity-block evidence. For each sample x call-region, call het SNPs (de novo, or at
 * trusted sites if provided), apply the strand-bias artifact filter, and report the divergence
 * block + copy-number estimate. Junction-agnostic -- finds novel duplication architectures that
 * faceaway's fixed breakpoints cannot.
 */
workflow HET_EVIDENCE {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    call_regions_fnp // path to call_regions.tsv
    genome_fnp       // path to reference FASTA (with .fai beside it)
    ch_mono          // channel: [ sample_id, monoclonal, fws ] (monoclonality gate)

    main:
    ch_ref = Channel.value(
        tuple(file(genome_fnp, checkIfExists: true), file("${genome_fnp}.fai", checkIfExists: true))
    )
    // distinct sentinels so the two optional inputs never collide on filename when both unset.
    // het_denovo decouples hetblock from the FWS panel: when set, hetblock discovers SNPs de novo
    // even if a curated het_trusted_sites_fnp is supplied for FWS (curated panels are usually too
    // sparse inside a divergence block to clear het_min_block_sites).
    ch_trusted   = (params.het_trusted_sites_fnp && !params.het_denovo)
        ? Channel.value(file(params.het_trusted_sites_fnp, checkIfExists: true))
        : Channel.value(file("${projectDir}/etc/NO_TRUSTED_SITES.txt"))
    ch_blacklist = params.het_artifact_blacklist_fnp
        ? Channel.value(file(params.het_artifact_blacklist_fnp, checkIfExists: true))
        : Channel.value(file("${projectDir}/etc/NO_BLACKLIST.txt"))

    // one het task per (sample, call-region)
    ch_regions = Channel
        .fromPath(call_regions_fnp, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.gene, row.chrom, row.call_start as int, row.call_end as int) }

    // attach per-sample monoclonality (default unknown if Fws wasn't run). Use combine(by:0), NOT
    // join(): there are MANY regions per sample (one per call_regions row) but only ONE mono entry
    // per sample, and join() is a strict 1:1 key match that would keep only the first region per
    // sample (CRT) and silently drop the rest. combine(by:0) is the correct one-to-many key join.
    ch_jobs = ch_bams.combine(ch_regions)              // [ sid, bam, bai, gene, chrom, start, end ]
        .map { row -> tuple(row[0], row) }             // key by sid
        .combine(ch_mono, by: 0)                       // [ sid, row, monoclonal, fws ] (one-to-many)
        .map { sid, row, mono, fws -> row + [mono, fws] }  // append mono + fws

    HETBLOCK(ch_jobs, ch_ref, ch_trusted, ch_blacklist)

    emit:
    summary = HETBLOCK.out.summary
    sites   = HETBLOCK.out.sites
    block   = HETBLOCK.out.block
}
