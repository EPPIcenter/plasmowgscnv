/*
 * Phase 3: rule-based coverage genotyper + truth-table integration + panel-of-normals.
 */

process GENOTYPE {
    tag "${sample_id}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(dcr), path(intervals_vcf), path(segments_vcf)
    path call_regions

    output:
    path "${sample_id}.gt.tsv", emit: gt

    script:
    """
    bcftools query -f '%CHROM\\t%POS\\t%INFO/END\\t[%CN\\t%QS\\t%QA\\t%NP]\\n' ${segments_vcf} > ${sample_id}.segments.tsv
    python -m pf_cnv.genotype --sample ${sample_id} --segments ${sample_id}.segments.tsv \\
        --dcr ${dcr} --call-regions ${call_regions} --out ${sample_id}.gt.tsv
    """
}

process INTEGRATE {
    tag 'integrate'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/integrate", mode: params.publish_dir_mode

    input:
    path genotypes,  stageAs: 'gt/*'
    path hetsummaries, stageAs: 'het/*'
    path faceaways,  stageAs: 'fa/*'
    path naivecov_summary
    path call_regions

    output:
    path 'integrated_calls.tsv', emit: calls

    script:
    def het_arg = hetsummaries.name != 'NO_HET.txt' ? '--hetblock het' : ''
    def fa_arg  = faceaways.name   != 'NO_FA.txt'  ? '--faceaway fa'   : ''
    def nc_arg  = naivecov_summary.name != 'NO_NC.txt' ? "--naivecov ${naivecov_summary}" : ''
    """
    python -m pf_cnv.integrate --genotype gt ${het_arg} ${fa_arg} ${nc_arg} \\
        --call-regions ${call_regions} \\
        --faceaway-proportion-threshold ${params.faceaway_proportion_threshold} \\
        --faceaway-min-reads ${params.faceaway_min_reads} \\
        --out integrated_calls.tsv
    """
}

process PON {
    tag 'panel_of_normals'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/pon", mode: params.publish_dir_mode

    input:
    path features

    output:
    path 'pon_recurrence.tsv', emit: recurrence
    path 'pon_blacklist.bed',  emit: blacklist

    script:
    """
    python -m pf_cnv.pon --features ${features} --threshold ${params.pon_max_recurrence_frac} \\
        --pad ${params.pon_merge_pad} \\
        --out-recurrence pon_recurrence.tsv --out-blacklist pon_blacklist.bed
    """
}
