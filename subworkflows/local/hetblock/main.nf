include { HETBLOCK } from '../../../modules/local/hetblock/main.nf'
include { COLLATE_TSV as COLLATE_HET_SUMMARY  } from '../../../modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_HET_SITES    } from '../../../modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_HET_BLOCK     } from '../../../modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_HET_BLOCK_SUB } from '../../../modules/local/combine/main.nf'

/*
 * Heterozygosity-block evidence. For each sample x call-region, call het SNPs (de novo, or at
 * trusted sites if provided), apply the strand-bias artifact filter, and report the divergence
 * block + copy-number estimate. Junction-agnostic -- finds novel duplication architectures that
 * faceaway's fixed breakpoints cannot.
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

    // one het task per (sample, region). Add-on regions (extra_regions_fnp, same schema plus the
    // optional bridge_gap/lines columns) are appended here; they never become call_regions loci --
    // no gCNV interval, no naivecov footprint, no Fws exclusion, no covscan-blacklist exemption, no
    // `final_call` row. That is what lets the chr11 13-11++ segment be measured for divergence
    // without gCNV being pointed at 70 kb whose proximal edge is inside the rRNA paralogy. The same
    // asset feeds covscan (--extra-regions); the `lines` column decides which consumers take a row.
    ch_extra_regions = params.extra_regions_fnp
        ? Channel.fromPath(params.extra_regions_fnp, checkIfExists: true)
        : Channel.empty()

    ch_regions = Channel
        .fromPath(call_regions_fnp, checkIfExists: true)
        .mix(ch_extra_regions)
        .splitCsv(header: true, sep: '\t')
        // `lines` is the shared asset's per-row opt-in (comma-separated consumer names). A row that
        // names consumers without naming hetblock is for covscan only -- e.g. a DELETED span, where
        // there is no surviving second copy to be divergent from. call_regions.onebased.tsv has no such
        // column, so its rows always pass.
        .filter { row -> !row.lines?.trim() ||
                         row.lines.split(',').collect { it.trim() }.contains('hetblock') }
        // `bridge_gap` is an OPTIONAL column: a region that names one overrides the global
        // params.het_bridge_gap. The right value is locus-specific -- measured on 94 local BAMs,
        // chr11dup wants 10 kb and CRT wants 0 -- so a single global knob cannot serve both.
        .map { row -> tuple(row.gene, row.chrom, row.call_start as int, row.call_end as int,
                            row.gene_start as int, row.gene_end as int,
                            (row.bridge_gap ?: '').toString().trim()
                                ? row.bridge_gap as int : params.het_bridge_gap as int) }

    // attach per-sample monoclonality (default unknown if Fws wasn't run). Use combine(by:0), NOT
    // join(): there are MANY regions per sample (one per call_regions row) but only ONE mono entry
    // per sample, and join() is a strict 1:1 key match that would keep only the first region per
    // sample (CRT) and silently drop the rest. combine(by:0) is the correct one-to-many key join.
    ch_jobs = ch_bams.combine(ch_regions)              // [ sid, bam, bai, gene, chrom, start, end, gstart, gend, bridge_gap ]
        .map { row -> tuple(row[0], row) }             // key by sid
        .combine(ch_mono, by: 0)                       // [ sid, row, monoclonal, fws ] (one-to-many)
        .map { sid, row, mono, fws -> row + [mono, fws] }  // append mono + fws

    HETBLOCK(ch_jobs, ch_ref, ch_trusted, ch_blacklist)

    // Fold the per-(sample x gene) outputs into one cohort file each: the two TSVs carry `sample`
    // (+ `gene` for the summary) columns, and the two BED tracks carry `sample|gene|...` in the BED
    // name column, so identity survives the concat. het_sites is the large one -> gzip it. The
    // per-sample summary channel is still emitted below for INTEGRATE (which stages it itself).
    COLLATE_HET_SUMMARY('het_summary.tsv',    HETBLOCK.out.summary.map { _s, _g, f -> f }.collect())
    COLLATE_HET_SITES('het_sites.tsv.gz',     HETBLOCK.out.sites.map   { _s, _g, f -> f }.collect())
    COLLATE_HET_BLOCK('het_blocks.bed',       HETBLOCK.out.block.map   { _s, _g, f -> f }.collect())
    COLLATE_HET_BLOCK_SUB('het_blocks.subthreshold.bed', HETBLOCK.out.block_sub.map { _s, _g, f -> f }.collect())

    emit:
    // The cohort-level collation, for consumers that want ONE file rather than N per-sample ones
    // (INTEGRATE: staging 25,000 per-sample het summaries segfaulted bash at 2,500 samples).
    combined = COLLATE_HET_SUMMARY.out
    summary = HETBLOCK.out.summary
    sites   = HETBLOCK.out.sites
    block   = HETBLOCK.out.block
}
