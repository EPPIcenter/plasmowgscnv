/*
 * Tandem duplications under 1 kb (the GCH1 promoter), too small for the depth lines. See docs/METHODS.md.
 *
 * MICRODUP scores each sample on its own, from its depth steps and the reads that cross the junction.
 * MICRODUP_COHORT then compares samples within a group, using those without a junction as the reference. If
 * most samples carry the duplication, it finds the single-copy level from the lowest peak instead.
 */

process MICRODUP {
    tag "${sample_id}"
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai)
    path regions
    path genome

    output:
    tuple val(sample_id), path("${sample_id}.microdup.tsv"), emit: microdup

    script:
    def extra_args = task.ext.args ?: ''
    // Needs the reference, to check that the clipped part of a read matches the opposite edge. Clipped
    // reads alone are not evidence: nearby repeats cause them in every sample.
    """
    python -m pf_cnv.microdup \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --fasta ${genome} \\
        --regions ${regions} \\
        --out ${sample_id}.microdup.tsv \\
        ${extra_args}
    """
}

process MICRODUP_COHORT {
    tag 'microdup_cohort'
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/microdup", mode: params.publish_dir_mode

    input:
    path per_sample, stageAs: 'per_sample/*'
    path manifest

    output:
    path 'microdup.tsv', emit: microdup

    script:
    def extra_args = task.ext.args ?: ''
    // Samples are compared within a group, because the single-copy level depends on the library prep.
    // Without a manifest they form one group.
    def man = manifest.name != 'NO_MANIFEST.txt' ? "--cohort-manifest ${manifest}" : ''
    """
    python -m pf_cnv.microdup_cohort \\
        --per-sample per_sample \\
        ${man} \\
        --out microdup.tsv \\
        ${extra_args}
    """
}
