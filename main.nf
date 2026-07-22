#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { paramsSummaryLog } from 'plugin/nf-schema'
include { FACEAWAY_EVIDENCE } from './subworkflows/local/faceaway/main.nf'
include { HET_EVIDENCE      } from './subworkflows/local/hetblock/main.nf'
include { COVERAGE_GCNV     } from './subworkflows/local/coverage_gcnv/main.nf'
include { COVERAGE_CLUSTER_WF } from './subworkflows/local/cluster/main.nf'
include { FWS_WF            } from './subworkflows/local/fws/main.nf'
include { NAIVECOV_WF       } from './subworkflows/local/naivecov/main.nf'
include { DELLY_SV          } from './subworkflows/local/delly/main.nf'
include { GENOTYPE; INTEGRATE; DELBREAK } from './modules/local/integrate/main.nf'
include { COLLATE_BED as COLLATE_GCNV_BLOCKS } from './modules/local/combine/main.nf'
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
    // optional subset: a 1-column file of sample entries (e.g. `8025874502`, `8025874502.*`, or
    // `8025874502.sorted.bam`). Each line is reduced to the id token (before the first '.') and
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

    // De-novo coverage-bias clustering -- produces a cohort manifest for gCNV.
    if (run_cluster) {
        COVERAGE_CLUSTER_WF(ch_bams, params.regions_class_fnp)
    }

    // Fws -> monoclonality (only with trusted sites). gCNV works on any COI; hetblock does not,
    // so Fws gates hetblock. Default per-sample monoclonality is 'unknown' when Fws is not run.
    ch_mono = ch_bams.map { sid, bam, bai -> tuple(sid, 'unknown', '') }
    if (run_fws && params.genome_fnp && params.het_trusted_sites_fnp) {
        FWS_WF(ch_bams, params.genome_fnp, params.het_trusted_sites_fnp, params.call_regions_fnp)
        ch_mono = FWS_WF.out.mono
    }

    def run_integrate = params.run_integrate.toString().toBoolean()
    def no_het = file("${projectDir}/etc/NO_HET.txt")
    def no_fa  = file("${projectDir}/etc/NO_FA.txt")
    def no_nc  = file("${projectDir}/etc/NO_NC.txt")
    def no_amp = file("${projectDir}/etc/NO_AMP.txt")

    // Evidence channels (default to sentinels so integrate can run with whatever lines are on).
    ch_faceaway = channel.value(no_fa)
    ch_het      = channel.value(no_het)
    ch_naivecov = channel.value(no_nc)
    ch_delbreak = channel.value(file("${projectDir}/etc/NO_DB.txt"))

    // hrp2/hrp3 deletion breakpoint classifier (coverage-pattern + TARE1) -- feeds integrate.
    if (run_integrate) {
        DELBREAK(ch_bams, file(params.call_regions_fnp))
        ch_delbreak = DELBREAK.out.delbreak.collect()
    }

    // Breakpoint (faceaway) evidence -- needs no reference genome.
    if (run_faceaway) {
        FACEAWAY_EVIDENCE(ch_bams, params.breakpoints_tandem_fnp, params.breakpoints_dtd_fnp)
        ch_faceaway = FACEAWAY_EVIDENCE.out.counts.map { sid, f -> f }.collect()
    }

    // Heterozygosity-block evidence -- requires a reference genome (superset of BAM contigs).
    if (run_hetblock && params.genome_fnp) {
        HET_EVIDENCE(ch_bams, params.call_regions_fnp, params.genome_fnp, ch_mono)
        ch_het = HET_EVIDENCE.out.summary.map { sid, gene, f -> f }.collect()
    } else if (run_hetblock) {
        log.warn "HET_EVIDENCE skipped: --genome_fnp not provided"
    }

    // Naive coverage-ratio CNV test -- a transparent complement to gCNV.
    if (run_naivecov && params.genome_fnp) {
        NAIVECOV_WF(ch_bams, params.regions_class_fnp, params.call_regions_fnp, params.genome_fnp)
        ch_naivecov = NAIVECOV_WF.out.summary
    } else if (run_naivecov) {
        log.warn "NAIVECOV_WF skipped: --genome_fnp not provided"
    }

    // Delly structural-variant discovery (OPTIONAL, standalone). Core-only; foregrounds
    // translocations. Not wired into integrate -- it publishes its own delly/ report, and each
    // per-sample summary carries an sWGA-artifact flag the user can filter on.
    if (run_delly && params.genome_fnp) {
        DELLY_SV(ch_bams, params.regions_class_fnp, params.genome_fnp)
    } else if (run_delly) {
        log.warn "DELLY_SV skipped: --genome_fnp not provided"
    }

    // Coverage-based CNV (GATK gCNV) -- trained per cohort. Cohort assignment: the manifest if
    // given, else a single 'all' cohort (all samples modelled together). Run --run_cluster first
    // if you want de-novo bias-based cohorts.
    if (run_gcnv && params.genome_fnp) {
        ch_cohort = params.cohort_manifest_fnp
            ? channel.fromPath(params.cohort_manifest_fnp, checkIfExists: true)
                     .splitCsv(header: true, sep: '\t').map { row -> tuple(row.sample, row.cohort) }
            : ch_bams.map { sid, bam, bai -> tuple(sid, 'all') }
        COVERAGE_GCNV(ch_bams, params.call_regions_fnp, params.genome_fnp, ch_cohort)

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
            INTEGRATE(
                GENOTYPE.out.gt.collect(),
                ch_het,
                ch_faceaway,
                ch_naivecov,
                ch_delbreak,
                GENOTYPE.out.amplicon.collect().ifEmpty(no_amp),
                file(params.call_regions_fnp),
            )
        }
    } else if (run_gcnv) {
        log.warn "COVERAGE_GCNV skipped: --genome_fnp not provided"
    }
}
