#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { paramsSummaryLog } from 'plugin/nf-schema'
include { FACEAWAY_EVIDENCE } from './subworkflows/local/faceaway/main.nf'
include { HET_EVIDENCE      } from './subworkflows/local/hetblock/main.nf'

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
    Channel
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

    // Breakpoint (faceaway) evidence -- needs no reference genome.
    FACEAWAY_EVIDENCE(
        ch_bams,
        params.breakpoints_tandem_fnp,
        params.breakpoints_dtd_fnp,
    )

    // Heterozygosity-block evidence -- requires a reference genome (superset of BAM contigs).
    if (params.genome_fnp) {
        HET_EVIDENCE(
            ch_bams,
            params.call_regions_fnp,
            params.genome_fnp,
        )
    } else {
        log.warn "HET_EVIDENCE skipped: --genome_fnp not provided"
    }
}
