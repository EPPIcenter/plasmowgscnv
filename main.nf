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
 * wgs_cnv_workflow -- P. falciparum CNV calling.
 *
 * Phase 0 entry: breakpoint read-pair evidence (faceaway). Coverage (GATK gCNV),
 * heterozygosity blocks and integration are added in later phases behind the same
 * config-driven, per-process-containerised structure.
 *
 * Inputs are genome-agnostic: a directory of indexed BAMs (--bam_dir) and, for the
 * coverage/het stages, a provided reference FASTA (--genome_fnp). See conf/params/pf_cnv.config.
 */

def build_bam_channel() {
    def delim = params.sample_id_delim
    // optional subset: a 1-column file of sample entries (e.g. `SAMPLE01`, `SAMPLE01.*`, or
    // `SAMPLE01.sorted.bam`). Each line is reduced to the id token (before the first '.') and
    // only matching BAMs are run -- handy when a directory has extra/QC-failed BAMs.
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

    // Two-layer validation: explicit required-param presence check with an actionable message.
    def required = [ bam_dir: '--bam_dir' ]
    def missing = required.findAll { key, _flag -> params[key] == null || params[key].toString().trim() == '' }
    if (!missing.isEmpty()) {
        error "Input validation failed:\n  Missing required parameter(s): " +
              missing.values().join(', ')
    }

    ch_bams = build_bam_channel()

    // Drop a self-documenting README into the results root (explains the output layout).
    PUBLISH_README(file("${projectDir}/assets/results_README.md"))

    // Coerce toggles robustly: a CLI `--run_x false` arrives as the STRING "false" (truthy in
    // Groovy), so compare via toBoolean() rather than truthiness.
    def run_cluster  = params.run_cluster.toString().toBoolean()
    def run_faceaway = params.run_faceaway.toString().toBoolean()
    def run_hetblock = params.run_hetblock.toString().toBoolean()
    def run_gcnv     = params.run_gcnv.toString().toBoolean()
    def run_naivecov = params.run_naivecov.toString().toBoolean()
    def run_fws      = params.run_fws.toString().toBoolean()
    def run_delly    = params.run_delly.toString().toBoolean()
    def run_covscan  = params.run_covscan.toString().toBoolean()
    def run_evertedscan = params.run_evertedscan.toString().toBoolean()

    // De-novo coverage-bias clustering -- produces a cohort manifest for gCNV, and (below) an
    // in-run cohorting for covscan/delbreak so `--run_cluster true` cohorts in a single pass
    // rather than only writing a manifest for a later one.
    def ch_cluster_manifest = null
    def ch_cluster_centroids = null
    if (run_cluster) {
        COVERAGE_CLUSTER_WF(ch_bams, params.regions_class_fnp)
        ch_cluster_manifest = COVERAGE_CLUSTER_WF.out.manifest
        ch_cluster_centroids = COVERAGE_CLUSTER_WF.out.centroids
        // --cluster_min_median_depth removes a too-shallow sample from EVERY line, not just from
        // the manifest: almost every module here is a coverage measure, and such a sample would
        // otherwise still be scored (badly) and still sit in a per-group null. Dropping it from the
        // manifest alone does not do that -- covscan maps an unlisted sample to an 'unassigned'
        // group rather than ignoring it. Applied here, after clustering has measured the depth and
        // before any consumer of ch_bams. The names are published in
        // cluster/cluster_excluded_samples.tsv with the depth and cutoff that removed them.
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

    // Cohorting for the per-group nulls, in precedence order: an explicitly supplied manifest,
    // else this run's de-novo clustering, else a sentinel meaning "one group". Nulls MUST be
    // per prep -- pooling the 5-prep global cohort made prep membership the dominant signal and
    // covscan fired on it (26-48% FP per locus; under 1% once split).
    def ch_cohorting = params.cohort_manifest_fnp
        ? channel.value(file(params.cohort_manifest_fnp, checkIfExists: true))
        : (ch_cluster_manifest ?: channel.value(file("${projectDir}/etc/NO_MANIFEST.txt")))

    // Per-line status tables, gathered into ONE top-level WARNINGS file. Any line that can skip a
    // sample mixes its table in here; see modules/local/warn/main.nf.
    def ch_status = Channel.empty()

    // Fws -> monoclonality (only with trusted sites). gCNV works on any COI; hetblock does not,
    // so Fws gates hetblock. Default per-sample monoclonality is 'unknown' when Fws is not run.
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
    // gCNV-derived inputs to INTEGRATE default to sentinels so integrate can run WITHOUT gCNV.
    ch_genotype = channel.value(no_gt)
    ch_amplicon = channel.value(no_amp)
    ch_microdup = channel.value(file("${projectDir}/etc/NO_MICRODUP.txt"))

    // Evidence channels (default to sentinels so integrate can run with whatever lines are on).
    ch_faceaway = channel.value(no_fa)
    ch_het      = channel.value(no_het)
    ch_naivecov = channel.value(no_nc)
    ch_delbreak = channel.value(file("${projectDir}/etc/NO_DB.txt"))
    ch_delbreak_rrna = channel.value(file("${projectDir}/etc/NO_DB_RRNA.txt"))

    // Coverage-scan evidence line. Independent of gCNV: it builds its own null from the coverage
    // alone, so it needs no trained model and no CNV-negative sample list. Runs its own 500 bp
    // mosdepth pass rather than sharing the clustering windows (different resolution needs).
    def ch_prep = channel.value(file("${projectDir}/etc/NO_PREP.txt"))
    // covscan's per-locus table feeds integrate as two evidence lines (a footprint aggregate and
    // an unsupervised segment), gated on covscan's OWN QC tier -- see load_covscan.
    def ch_covscan_loci = channel.value(file("${projectDir}/etc/NO_CS.txt"))
    // Shared-schema block BEDs, accumulated from whichever coverage lines actually ran. These are
    // the search space for de-novo everted junction discovery (EVERTEDSCAN_WF, below).
    def ch_block_beds = channel.empty()
    def ch_covscan_samples = channel.value(file(params.empty_file_fnp))
    // per-sample mosdepth coverage, for EVERTED_CONFIRM's footprint test (covscan's 500 bp pass)
    def ch_cov_regions = channel.empty()
    if (run_covscan) {
        COVSCAN_WF(ch_bams, params.regions_class_fnp,
                   file(params.covscan_control_bed_fnp, checkIfExists: true),
                   file(params.call_regions_fnp, checkIfExists: true),
                   params.extra_regions_fnp
                       ? file(params.extra_regions_fnp, checkIfExists: true)
                       : file("${projectDir}/etc/NO_EXTRA_REGIONS.txt"),
                   file(params.breakpoints_tandem_fnp, checkIfExists: true),
                   // gCNV trains on this same list; covscan's null merely PREFERS it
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
        // covscan classifies coverage UNIFORMITY from shape (lag-1 autocorrelation), so the label
        // that gates Delly and relaxes delbreak's chr11 threshold is derived, not supplied. It
        // names a phenotype, not a protocol -- hybrid capture or a degraded library look the same
        // to it, and the same coverage damage is what flattens the chr11 ratio either way. An
        // explicit --delbreak_prep_manifest_fnp still takes precedence for delbreak (below).
        ch_prep = COVSCAN_WF.out.covclass
        ch_covscan_loci = COVSCAN_WF.out.loci
        ch_block_beds = ch_block_beds.mix(COVSCAN_WF.out.blocks, COVSCAN_WF.out.discovery_blocks)
        // per-sample coverage_class (uniform | swga_like) -- the sWGA gate for everted discovery
        ch_covscan_samples = COVSCAN_WF.out.samples
        ch_cov_regions = COVSCAN_WF.out.regions
    }

    // hrp2/hrp3 deletion breakpoint classifier (coverage-pattern + TARE1) -- feeds integrate.
    //
    // Placed AFTER covscan so it can consume `ch_prep`, covscan's DERIVED prep label. delbreak's
    // chr11 duplication threshold has to relax on sWGA-like coverage (matched strain pairs: chr11
    // 1.737 -> 0.82, under the 1.5 WGS cut), and covscan already measures that from coverage shape
    // and writes covscan_coverage_class.tsv in exactly --prep-manifest's format. Wiring it only to
    // Delly meant an all-sWGA cohort silently kept the WGS threshold unless someone hand-wrote a
    // manifest: on IMMERSE Uganda (374/374 classified swga_like) that left 9 of 10 clonal hrp3
    // deletions -- chr13 window at 0.000, covscan cn 0.13-0.16 -- as `indeterminate_no_mechanism`.
    if (run_integrate) {
        // Prep label, in precedence order: an explicitly supplied manifest, else covscan's derived
        // coverage_class ("swga_like" matches the default --swga-prep-pattern by design), else the
        // NO_PREP sentinel, which keeps the WGS threshold for every sample. `ch_prep` is a value
        // channel (covscan's inputs all are), so it fans out across the per-sample DELBREAK.
        DELBREAK(ch_bams, file(params.call_regions_fnp),
                 params.delbreak_prep_manifest_fnp
                     ? channel.value(file(params.delbreak_prep_manifest_fnp, checkIfExists: true))
                     : ch_prep)
        ch_delbreak = DELBREAK.out.delbreak.collect()
        // Fold the per-sample files into one cohort TSV and PUBLISH it. The per-sample outputs are
        // otherwise integrate-only and never leave work/, which makes the deletion evidence the one
        // line that cannot be replayed from a published results dir (every other line -- gCNV
        // segments + dCR, faceaway, naivecov, hetblock sites, amplicon scores -- already is).
        COLLATE_DELBREAK('delbreak.tsv', ch_delbreak)

        // Re-score the chr11 mechanism against a same-prep reference. The per-sample step compares
        // a duplication window to a local baseline, which is threshold-fragile across libraries of
        // different depth: HB3-02 (a known hrp3 deletion) scored 1.445 against a 1.5 cut and was
        // left indeterminate. Only promotes indeterminates, so it is safe to run unconditionally;
        // with no manifest, or fewer than 3 scorable intact samples in a group, it passes through.
        if (params.run_delbreak_cohort.toString().toBoolean()) {
            DELBREAK_COHORT(ch_delbreak, ch_cohorting)
            ch_delbreak = DELBREAK_COHORT.out.delbreak
        }

        // chr05/chr07 A-type rRNA rearrangement (05-/07++) -- the counterpart of DELBREAK's
        // chr11/chr13 S-type work, and the only line that calls it. Unlike the hrp loci this one
        // resolves the duplication's extent per sample, because only its LEFT edge is fixed.
        if (params.run_delbreak_rrna.toString().toBoolean()) {
            DELBREAK_RRNA(ch_bams)
            ch_delbreak_rrna = DELBREAK_RRNA.out.rrna.map { _s, f -> f }.collect()
            // published for the same reason as delbreak.tsv: the per-sample files are otherwise
            // integrate-only and never leave work/, which would make this the one evidence line
            // that cannot be replayed from a results dir.
            COLLATE_DELBREAK_RRNA('delbreak_rrna.tsv', ch_delbreak_rrna)
        }
    }

    // Sub-kilobase tandem duplications (GCH1 promoter). Deliberately separate from the footprint
    // lines: at ~437 bp the event is below every span floor they enforce. Per-sample scoring is
    // null-free, so the cohort stage can seed its null from verified negatives and fall back to a
    // lowest-mode baseline where carriers are the majority -- which they are in much of Africa.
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

    // Breakpoint (faceaway) evidence -- needs no reference genome.
    if (run_faceaway) {
        FACEAWAY_EVIDENCE(ch_bams, params.breakpoints_tandem_fnp, params.breakpoints_dtd_fnp)
        // The COLLATED cohort file, not the per-sample ones: INTEGRATE stages these with
        // `stageAs: 'fa/*'`, and 2,500 + 25,000 per-sample links built a 32,000-statement stage
        // script that SEGFAULTED bash (exit 139, no stderr, identical on every retry). integrate
        // reads either shape -- see pf_cnv.integrate._glob.
        ch_faceaway = FACEAWAY_EVIDENCE.out.combined
    }

    // Heterozygosity-block evidence -- requires a reference genome (superset of BAM contigs).
    if (run_hetblock && params.genome_fnp) {
        HET_EVIDENCE(ch_bams, params.call_regions_fnp, params.genome_fnp, ch_mono)
        ch_het = HET_EVIDENCE.out.combined            // collated; see the note above
    } else if (run_hetblock) {
        log.warn "HET_EVIDENCE skipped: --genome_fnp not provided"
    }

    // Naive coverage-ratio CNV test -- a transparent complement to gCNV.
    if (run_naivecov && params.genome_fnp) {
        NAIVECOV_WF(ch_bams, params.regions_class_fnp, params.call_regions_fnp, params.genome_fnp)
        ch_naivecov = NAIVECOV_WF.out.summary
        ch_block_beds = ch_block_beds.mix(NAIVECOV_WF.out.blocks)
    } else if (run_naivecov) {
        log.warn "NAIVECOV_WF skipped: --genome_fnp not provided"
    }

    // Delly structural-variant discovery (OPTIONAL, standalone). Core-only; foregrounds
    // translocations. Not wired into integrate -- it publishes its own delly/ report, and each
    // per-sample summary carries an sWGA-artifact flag the user can filter on.
    if (run_delly && params.genome_fnp) {
        DELLY_SV(ch_bams, params.regions_class_fnp, params.genome_fnp, ch_prep,
                 file(params.call_regions_fnp, checkIfExists: true))
        ch_status = ch_status.mix(DELLY_SV.out.status)
    } else if (run_delly) {
        log.warn "DELLY_SV skipped: --genome_fnp not provided"
    }

    // Coverage-based CNV (GATK gCNV) -- trained per cohort. Cohort assignment: the manifest if
    // given, else a single 'all' cohort (all samples modelled together). Run --run_cluster first
    // if you want de-novo bias-based cohorts.
    if (run_gcnv && params.genome_fnp) {
        // Cohort assignment, in precedence order: an explicit manifest, else the manifest
        // --run_cluster just produced in THIS run, else a single 'all' cohort.
        //
        // The middle case used to be missing, which made --run_cluster mean different things to
        // different consumers: covscan and delbreak_cohort picked up the fresh manifest (see
        // ch_cohorting above) while gCNV silently fell through to modelling every sample as one
        // cohort. That is the pooling failure this pipeline already has evidence about -- pooling
        // the 5-prep global cohort made prep membership the dominant signal -- so the two must
        // agree.
        def ch_cluster_cohort = ch_cluster_manifest
            ? ch_cluster_manifest.splitCsv(header: true, sep: '\t')
                                 .map { row -> tuple(row.sample, row.cohort) }
            : null
        ch_cohort = params.cohort_manifest_fnp
            ? channel.fromPath(params.cohort_manifest_fnp, checkIfExists: true)
                     .splitCsv(header: true, sep: '\t').map { row -> tuple(row.sample, row.cohort) }
            : (ch_cluster_cohort ?: ch_bams.map { sid, bam, bai -> tuple(sid, 'all') })
        // true only when the assignment is a REAL clustering shared with covscan/delbreak_cohort,
        // not the single-'all' fallback -- BUILD LIBRARY reuses it only then.
        def cohort_is_shared = (params.cohort_manifest_fnp as boolean) || (ch_cluster_cohort != null)
        // Centroids may only accompany the library when the SHARED assignment is the one this run
        // computed. A supplied --cohort_manifest_fnp wins over --run_cluster for ch_cohort above, so
        // if both are given the de-novo centroids describe DIFFERENT groups than the models --
        // publishing them would mis-route every future APPLY LIBRARY sample. Empty is correct there.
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

        // One row per sample per COUNTING PASS -- `ok`, or `unparseable_bam` for an input GATK
        // could not read. A sample silently absent from the gCNV line looks identical to one that
        // simply had no data, so this table is what makes a malformed INPUT FILE visible.
        //
        // collectFile, NOT a staged collate: in --gcnv_build_library mode every sample is counted
        // TWICE (once over the preprocessed intervals for training, once over the filtered ones for
        // case calling), so two identically-named status files exist per sample and staging them
        // together is a name collision. Merging by CONTENT sidesteps that -- and it keeps both
        // rows, which matters because the passes are not interchangeable: a failure in the training
        // pass only drops the sample from model training, while a failure in the case pass means it
        // gets no calls at all. Collapsing them to one row could hide either.
        ch_gcnv_status_tsv = COVERAGE_GCNV.out.gcnv_status
            .collectFile(name: 'gcnv_status.tsv', keepHeader: true, skip: 1, sort: true,
                         storeDir: "${params.outdir}/gcnv")
        ch_status = ch_status.mix(ch_gcnv_status_tsv)

        // Phase 3: rule-based genotype per sample, then truth-table integration across all lines.
        if (run_integrate) {
            GENOTYPE(
                COVERAGE_GCNV.out.calls,
                file(params.call_regions_fnp),
                file(params.breakpoints_tandem_fnp),
                file(params.breakpoints_dtd_fnp),
            )
            // Fold the per-sample gCNV dup/del segment BEDs into one cohort track (each row's BED
            // name carries `sample|CN..|..`); replaces the per-sample blocks/gcnv/*.gcnv_blocks.bed.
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

    // INTEGRATE is NO LONGER NESTED UNDER gCNV. Its sample universe is the union over every
    // evidence line and each gCNV-derived field degrades to empty, so a --run_gcnv false run still
    // yields calls.tsv from covscan + het + faceaway + naivecov + delbreak + microdup. Previously a
    // pipeline without gCNV produced no calls at all, which threw away lines that stand on their
    // own -- and gCNV is weakest exactly where cohorts are small.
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

    // De-novo everted-junction discovery (OPTIONAL, standalone -- like Delly, it is NOT wired
    // into integrate). Searches the blocks the coverage lines found for a tandem junction, which
    // is the gap the curated-breakpoint faceaway line cannot close: scored against gCNV copy
    // number it reaches ~42% recall, and 8 of its 14 missed carriers have ZERO everted evidence
    // at any catalogued breakpoint. Candidates from covscan `swga_like` libraries are reported
    // with discovery_call=0 rather than dropped.
    if (run_evertedscan) {
        EVERTEDSCAN_WF(ch_bams, ch_block_beds.collect(), ch_covscan_samples,
                       params.het_artifact_blacklist_fnp, params.breakpoints_tandem_fnp,
                       params.covscan_paralog_bed_fnp ?: "${projectDir}/assets/paralog_genes.bed",
                       params.everted_gff_fnp, ch_cov_regions)
    }

    // One WARNINGS file at the top of the results dir, written after every line that can
    // skip a sample has contributed its status table. `.ifEmpty([])` so the file exists even
    // when no line produced one -- it then says nothing could be CHECKED, which is a
    // different statement from 'nothing was wrong'.
    WARNINGS_REPORT(ch_status.collect().ifEmpty([]))
}
