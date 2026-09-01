process DELBREAK_RRNA {
    tag "${sample_id}"
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}.delbreak_rrna.tsv"), emit: rrna

    script:
    def extra_args = task.ext.args ?: ''
    // Same data requirement as DELBREAK: this needs FULL-GENOME (not core-filtered) BAMs. The chr05
    // arm runs to its core boundary and the chr07 breakpoints sit just inside chr07's, so a
    // core-filtered BAM still carries both -- but a BAM trimmed harder does not, and the module
    // reports subtelomere_covered=False so the result reads as uncallable-by-provenance rather than
    // as a confident negative.
    """
    python -m pf_cnv.delbreak_rrna \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --out ${sample_id}.delbreak_rrna.tsv \\
        ${extra_args}
    """
}
