#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { paramsSummaryLog } from 'plugin/nf-schema'
include { FACEAWAY_EVIDENCE } from './subworkflows/local/faceaway/main.nf'
include { HET_EVIDENCE      } from './subworkflows/local/hetblock/main.nf'
include { COVERAGE_GCNV     } from './subworkflows/local/coverage_gcnv/main.nf'
include { COVERAGE_CLUSTER_WF } from './subworkflows/local/cluster/main.nf'
include { COVSCAN_WF } from './subworkflows/local/covscan/main.nf'
include { EVERTEDSCAN_WF } from './subworkflows/local/evertedscan/main.nf'
include { FWS_WF            } from './subworkflows/local/fws/main.nf'
include { NAIVECOV_WF       } from './subworkflows/local/naivecov/main.nf'
include { DELLY_SV          } from './subworkflows/local/delly/main.nf'
include { GENOTYPE; INTEGRATE; DELBREAK; DELBREAK_COHORT } from './modules/local/integrate/main.nf'
include { DELBREAK_RRNA } from './modules/local/delbreak_rrna/main.nf'
include { MICRODUP; MICRODUP_COHORT } from './modules/local/microdup/main.nf'
include { COLLATE_BED as COLLATE_GCNV_BLOCKS } from './modules/local/combine/main.nf'
include { COLLATE_BED as COLLATE_GCNV_BLOCKS_LOW } from './modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELBREAK    } from './modules/local/combine/main.nf'
include { COLLATE_TSV as COLLATE_DELBREAK_RRNA } from './modules/local/combine/main.nf'
include { WARNINGS_REPORT } from './modules/local/warn/main.nf'
include { PUBLISH_README } from './modules/local/report/main.nf'

/*
 * plasmowgscnv: copy-number calling for P. falciparum from whole-genome sequencing.
 *
 * Runs several independent evidence lines (read depth, read pairs at breakpoints, heterozygosity) on a
 * directory of indexed BAMs, then combines them into one call per sample and gene. Lines that need the
 * reference are skipped without --genome_fnp. Parameters are in conf/params/pf_cnv.config.
 */

// Which code ran: the git tag/commit, with `-dirty` if tracked files were edited. A version number alone
// cannot tell two development checkouts apart. Null when the repo has no git history (e.g. a zip).
def code_revision() {
    if (workflow.commitId) { return workflow.commitId.take(10) }
    try {
        def proc = ['git', '-C', projectDir.toString(), 'describe', '--tags', '--always', '--dirty'].execute()
        def out = proc.text.trim()
        return proc.waitFor() == 0 && out ? out : null
    }
    catch (IOException _e) {
        return null
    }
}

def build_bam_channel() {
    def delim = params.sample_id_delim
    // Optional one-column list of samples to run; each line is cut at the first '.'.
    def subset = null
    if (params.sample_subset_fnp) {
        subset = file(params.sample_subset_fnp, checkIfExists: true).readLines()
            .findAll { it?.trim() }
            .collect { it.trim().tokenize('.')[0] }
            .toSet()
    }
    channel
        .fromPath("${params.bam_dir}/${params.bam_glob}", checkIfExists: true)
        .map { bam ->
            def name = bam.getName()
            def sid  = delim ? name.substring(0, name.indexOf(delim)) : bam.getBaseName()
            def bai  = file("${bam}.bai")
            if (!bai.exists()) {
                bai = file("${bam.getParent()}/${bam.getBaseName()}.bai")
            }
            if (!bai.exists()) {
                error "No BAM index (.bai) found for ${bam}"
            }
            tuple(sid, bam, bai)
        }
        .filter { sid, bam, bai -> subset == null || subset.contains(sid) }
}

workflow {
    main:
    log.info paramsSummaryLog(workflow)

    def required = [ bam_dir: '--bam_dir' ]
    def missing = required.findAll { key, _flag -> params[key] == null || params[key].toString().trim() == '' }
    if (!missing.isEmpty()) {
        error "Input validation failed:\n  Missing required parameter(s): " +
              missing.values().join(', ')
    }

    ch_bams = build_bam_channel()

    PUBLISH_README(
        file("${projectDir}/assets/results_README.md"),
        workflow.manifest.version,
        code_revision() ?: '',
    )

    // `--run_x false` on the command line arrives as the string "false", which Groovy treats as true, so
    // convert with toBoolean().
    def run_cluster  = params.run_cluster.toString().toBoolean()
    def run_faceaway = params.run_faceaway.toString().toBoolean()
    def run_hetblock = params.run_hetblock.toString().toBoolean()
    def run_gcnv     = params.run_gcnv.toString().toBoolean()
    def run_naivecov = params.run_naivecov.toString().toBoolean()
    def run_fws      = params.run_fws.toString().toBoolean()
    def run_delly    = params.run_delly.toString().toBoolean()
    def run_covscan  = params.run_covscan.toString().toBoolean()
    def run_evertedscan = params.run_evertedscan.toString().toBoolean()

    // Group samples by coverage bias. gCNV, covscan and delbreak use the groups in this same run.
    def ch_cluster_manifest = null
    def ch_cluster_centroids = null
    if (run_cluster) {
        COVERAGE_CLUSTER_WF(ch_bams, params.regions_class_fnp)
        ch_cluster_manifest = COVERAGE_CLUSTER_WF.out.manifest
        ch_cluster_centroids = COVERAGE_CLUSTER_WF.out.centroids
        // Samples below --cluster_min_median_depth are removed from every line, because covscan would still
        // score a sample that is only missing from the manifest.
        if ((params.cluster_min_median_depth as double) > 0) {
            ch_excluded_ids = COVERAGE_CLUSTER_WF.out.excluded
                .splitCsv(header: true, sep: '\t')
                .map { row -> row.sample }
                .collect()
                .ifEmpty([])
            ch_bams = ch_bams.combine(ch_excluded_ids.map { [it] })
                .filter { sid, bam, bai, drop -> !(sid in drop) }
                .map { sid, bam, bai, _drop -> tuple(sid, bam, bai) }
        }
    }

    // Sample groups, in order of preference: the supplied manifest, this run's clustering, or a placeholder
    // that means one group. Preps should not share a group: their coverage differs more than a CNV does.
    def ch_cohorting = params.cohort_manifest_fnp
        ? channel.value(file(params.cohort_manifest_fnp, checkIfExists: true))
        : (ch_cluster_manifest ?: channel.value(file("${projectDir}/etc/NO_MANIFEST.txt")))

    // Tables of samples that a line could not process, gathered into one WARNINGS file.
    def ch_status = Channel.empty()

    // Fws says which samples are monoclonal. Only hetblock needs this; without Fws the status is 'unknown'.
    ch_mono = ch_bams.map { sid, bam, bai -> tuple(sid, 'unknown', '') }
    if (run_fws && params.genome_fnp && params.het_trusted_sites_fnp) {
        FWS_WF(ch_bams, params.genome_fnp, params.het_trusted_sites_fnp, params.call_regions_fnp,
               params.fws_meta_fnp)
        ch_mono = FWS_WF.out.mono
        ch_status = ch_status.mix(FWS_WF.out.status)
    } else if (params.fws_meta_fnp) {
        log.warn "--fws_meta_fnp ignored: Fws is not running (needs --run_fws, --genome_fnp and " +
                 "--het_trusted_sites_fnp)"
    }

    def run_integrate = params.run_integrate.toString().toBoolean()
    def no_het = file("${projectDir}/etc/NO_HET.txt")
    def no_fa  = file("${projectDir}/etc/NO_FA.txt")
    def no_nc  = file("${projectDir}/etc/NO_NC.txt")
    def no_amp = file("${projectDir}/etc/NO_AMP.txt")
    def no_gt  = file("${projectDir}/etc/NO_GT.txt")
    // Each evidence input starts as an empty placeholder file, so integrate runs with whichever lines ran.
    ch_genotype = channel.value(no_gt)
    ch_amplicon = channel.value(no_amp)
    ch_microdup = channel.value(file("${projectDir}/etc/NO_MICRODUP.txt"))

    ch_faceaway = channel.value(no_fa)
    ch_het      = channel.value(no_het)
    ch_naivecov = channel.value(no_nc)
    ch_delbreak = channel.value(file("${projectDir}/etc/NO_DB.txt"))
    ch_delbreak_rrna = channel.value(file("${projectDir}/etc/NO_DB_RRNA.txt"))

    // covscan builds its reference from the samples in the run, so it needs no trained model.
    def ch_prep = channel.value(file("${projectDir}/etc/NO_PREP.txt"))
    def ch_covscan_loci = channel.value(file("${projectDir}/etc/NO_CS.txt"))
    // Depth blocks from every line that ran. EVERTEDSCAN searches them for junctions.
    def ch_block_beds = channel.empty()
    def ch_covscan_samples = channel.value(file(params.empty_file_fnp))
    // per-sample depth, for EVERTED_CONFIRM
    def ch_cov_regions = channel.empty()
    if (run_covscan) {
        COVSCAN_WF(ch_bams, params.regions_class_fnp,
                   file(params.covscan_control_bed_fnp, checkIfExists: true),
                   file(params.call_regions_fnp, checkIfExists: true),
                   params.extra_regions_fnp
                       ? file(params.extra_regions_fnp, checkIfExists: true)
                       : file("${projectDir}/etc/NO_EXTRA_REGIONS.txt"),
                   file(params.breakpoints_tandem_fnp, checkIfExists: true),
                   // known CNV-negative samples: gCNV trains on them, covscan prefers them as references
                   params.gcnv_training_subset_fnp
                       ? file(params.gcnv_training_subset_fnp, checkIfExists: true)
                       : file("${projectDir}/etc/NO_NEUTRALS.txt"),
                   params.covscan_paralog_bed_fnp
                       ? file(params.covscan_paralog_bed_fnp, checkIfExists: true)
                       : file("${projectDir}/etc/NO_PARALOGS.txt"),
                   params.covscan_artifact_blacklist_fnp
                       ? file(params.covscan_artifact_blacklist_fnp, checkIfExists: true)
                       : file("${projectDir}/etc/NO_BLACKLIST.txt"),
                   ch_cohorting, params.genome_fnp)
        // covscan labels each group's coverage as uniform or swga_like. Delly and delbreak use the label;
        // --delbreak_prep_manifest_fnp overrides it for delbreak.
        ch_prep = COVSCAN_WF.out.covclass
        ch_covscan_loci = COVSCAN_WF.out.loci
        ch_block_beds = ch_block_beds.mix(COVSCAN_WF.out.blocks, COVSCAN_WF.out.discovery_blocks)
        // evertedscan makes no discovery call in an swga_like sample
        ch_covscan_samples = COVSCAN_WF.out.samples
        ch_cov_regions = COVSCAN_WF.out.regions
    }

    // hrp2/hrp3 deletions. Placed after covscan because sWGA-like coverage weakens the duplication signal,
    // and covscan's label tells delbreak when to use its lower cutoff.
    if (run_integrate) {
        // prep label: the supplied manifest, else covscan's label
        DELBREAK(ch_bams, file(params.call_regions_fnp),
                 params.delbreak_prep_manifest_fnp
                     ? channel.value(file(params.delbreak_prep_manifest_fnp, checkIfExists: true))
                     : ch_prep)
        ch_delbreak = DELBREAK.out.delbreak.collect()
        // published, so that calls can be traced back to this evidence
        COLLATE_DELBREAK('delbreak.tsv', ch_delbreak)

        // Compare the chr11 duplication with samples of the same prep that still have hrp3. This can only
        // resolve an unclear mechanism; without a manifest the table passes through unchanged.
        if (params.run_delbreak_cohort.toString().toBoolean()) {
            DELBREAK_COHORT(ch_delbreak, ch_cohorting)
            ch_delbreak = DELBREAK_COHORT.out.delbreak
        }

        // chr05/chr07 rearrangement. The duplication's end is worked out for each sample.
        if (params.run_delbreak_rrna.toString().toBoolean()) {
            DELBREAK_RRNA(ch_bams)
            ch_delbreak_rrna = DELBREAK_RRNA.out.rrna.map { _s, f -> f }.collect()
            COLLATE_DELBREAK_RRNA('delbreak_rrna.tsv', ch_delbreak_rrna)
        }
    }

    // Tandem duplications under 1 kb (GCH1 promoter), too small for the depth lines. The sample step needs
    // no reference samples; the cohort step then finds the single-copy level, even if carriers are common.
    if (params.run_microdup.toString().toBoolean()) {
        if (params.genome_fnp) {
            MICRODUP(ch_bams,
                     channel.value(file(params.microdup_regions_fnp, checkIfExists: true)),
                     channel.value(file(params.genome_fnp, checkIfExists: true)))
            MICRODUP_COHORT(MICRODUP.out.microdup.map { _s, f -> f }.collect(), ch_cohorting)
            ch_microdup = MICRODUP_COHORT.out.microdup
        } else {
            log.warn "MICRODUP skipped: --genome_fnp not provided (the junction test needs the reference)"
        }
    }

    // Read pairs at known breakpoints; needs no reference genome.
    if (run_faceaway) {
        FACEAWAY_EVIDENCE(ch_bams, params.breakpoints_tandem_fnp, params.breakpoints_dtd_fnp)
        // One combined file, not one per sample: staging tens of thousands of files can crash the task's
        // shell.
        ch_faceaway = FACEAWAY_EVIDENCE.out.combined
    }

    // Heterozygous blocks.
    if (run_hetblock && params.genome_fnp) {
        HET_EVIDENCE(ch_bams, params.call_regions_fnp, params.genome_fnp, ch_mono)
        ch_het = HET_EVIDENCE.out.combined
    } else if (run_hetblock) {
        log.warn "HET_EVIDENCE skipped: --genome_fnp not provided"
    }

    // Simple depth ratio, as a transparent complement to gCNV.
    if (run_naivecov && params.genome_fnp) {
        NAIVECOV_WF(ch_bams, params.regions_class_fnp, params.call_regions_fnp, params.genome_fnp)
        ch_naivecov = NAIVECOV_WF.out.summary
        ch_block_beds = ch_block_beds.mix(NAIVECOV_WF.out.blocks)
    } else if (run_naivecov) {
        log.warn "NAIVECOV_WF skipped: --genome_fnp not provided"
    }

    // Structural variants. Report only: not used by integrate.
    if (run_delly && params.genome_fnp) {
        DELLY_SV(ch_bams, params.regions_class_fnp, params.genome_fnp, ch_prep,
                 file(params.call_regions_fnp, checkIfExists: true))
        ch_status = ch_status.mix(DELLY_SV.out.status)
    } else if (run_delly) {
        log.warn "DELLY_SV skipped: --genome_fnp not provided"
    }

    // GATK gCNV, trained per group.
    if (run_gcnv && params.genome_fnp) {
        // Groups: the supplied manifest, else this run's clustering, else one group. Keep this the same as
        // ch_cohorting above, so that every line uses the same groups.
        def ch_cluster_cohort = ch_cluster_manifest
            ? ch_cluster_manifest.splitCsv(header: true, sep: '\t')
                                 .map { row -> tuple(row.sample, row.cohort) }
            : null
        ch_cohort = params.cohort_manifest_fnp
            ? channel.fromPath(params.cohort_manifest_fnp, checkIfExists: true)
                     .splitCsv(header: true, sep: '\t').map { row -> tuple(row.sample, row.cohort) }
            : (ch_cluster_cohort ?: ch_bams.map { sid, bam, bai -> tuple(sid, 'all') })
        // false when every sample is in one default group; the library then does its own clustering
        def cohort_is_shared = (params.cohort_manifest_fnp as boolean) || (ch_cluster_cohort != null)
        // Publish centroids only if this run's clustering made the groups. With a supplied manifest they
        // would describe different groups, and new samples would be matched to the wrong model.
        def ch_gcnv_centroids = (!params.cohort_manifest_fnp && ch_cluster_centroids)
            ? ch_cluster_centroids
            : channel.empty()
        if (params.gcnv_build_library && cohort_is_shared && params.cohort_manifest_fnp) {
            log.warn("gCNV build-library: the cohort manifest was SUPPLIED, so no cluster centroids " +
                     "ship with the library. Its models stay usable via --cohort_manifest_fnp, but " +
                     "APPLY LIBRARY cannot centroid-match NEW samples against it. Use --run_cluster " +
                     "true (without --cohort_manifest_fnp) to build a self-describing library.")
        }
        COVERAGE_GCNV(ch_bams, params.call_regions_fnp, params.genome_fnp, ch_cohort,
                      cohort_is_shared, ch_gcnv_centroids)

        // One row per sample and counting pass: `ok`, or `unparseable_bam` if GATK could not read the BAM.
        //
        // Merged with collectFile because a library build counts each sample twice (for training and for
        // calling), and two files with the same name cannot be staged together. Both rows are kept: failing
        // the first pass only leaves the sample out of training, but failing the second means it has no
        // calls.
        ch_gcnv_status_tsv = COVERAGE_GCNV.out.gcnv_status
            .collectFile(name: 'gcnv_status.tsv', keepHeader: true, skip: 1, sort: true,
                         storeDir: "${params.outdir}/gcnv")
        ch_status = ch_status.mix(ch_gcnv_status_tsv)

        if (run_integrate) {
            GENOTYPE(
                COVERAGE_GCNV.out.calls,
                file(params.call_regions_fnp),
                file(params.breakpoints_tandem_fnp),
                file(params.breakpoints_dtd_fnp),
            )
            COLLATE_GCNV_BLOCKS('gcnv_blocks.bed', GENOTYPE.out.gcnv_bed.collect())
            ch_block_beds = ch_block_beds.mix(COLLATE_GCNV_BLOCKS.out)
            COLLATE_GCNV_BLOCKS_LOW('gcnv_blocks.lowqual.bed',
                                    GENOTYPE.out.gcnv_bed_lowqual.collect())
            ch_genotype = GENOTYPE.out.gt.collect()
            ch_amplicon = GENOTYPE.out.amplicon.collect().ifEmpty(no_amp)
        }
    } else if (run_gcnv) {
        log.warn "COVERAGE_GCNV skipped: --genome_fnp not provided"
    }

    // Runs with or without gCNV: a sample is included if any line has data for it.
    if (run_integrate) {
        INTEGRATE(
            ch_genotype,
            ch_het,
            ch_faceaway,
            ch_naivecov,
            ch_delbreak,
            ch_delbreak_rrna,
            ch_amplicon,
            ch_covscan_loci,
            ch_microdup,
            file(params.call_regions_fnp),
            params.extra_regions_fnp
                ? file(params.extra_regions_fnp, checkIfExists: true)
                : file("${projectDir}/etc/NO_EXTRA_REGIONS.txt"),
        )
    }

    // Look for new tandem junctions in the depth blocks, to find breakpoints that are not in the curated
    // list. Report only: not used by integrate.
    if (run_evertedscan) {
        EVERTEDSCAN_WF(ch_bams, ch_block_beds.collect(), ch_covscan_samples,
                       params.het_artifact_blacklist_fnp, params.breakpoints_tandem_fnp,
                       params.covscan_paralog_bed_fnp ?: "${projectDir}/assets/paralog_genes.bed",
                       params.everted_gff_fnp, ch_cov_regions)
    }

    // Written even if no line reported a status; it then says that nothing could be checked.
    WARNINGS_REPORT(ch_status.collect().ifEmpty([]))
}
