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
    // Needs full-genome BAMs. If the chromosome ends were filtered out, the table says so
    // (subtelomere_covered=False) rather than reporting a negative.
    """
    python -m pf_cnv.delbreak_rrna \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --out ${sample_id}.delbreak_rrna.tsv \\
        ${extra_args}
    """
}
