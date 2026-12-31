process FACEAWAY {
    tag "${sample_id}"
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai)
    path tandem
    path dtd

    output:
    tuple val(sample_id), path("${sample_id}.faceaway.tsv"),      emit: counts
    tuple val(sample_id), path("${sample_id}.mate_landing.tsv"),  emit: mate_landing, optional: true

    script:
    def extra_args = task.ext.args ? task.ext.args : ''
    def mate_landing = params.faceaway_emit_mate_landing ? "--mate-landing ${sample_id}.mate_landing.tsv" : ''
    """
    python -m pf_cnv.faceaway \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --tandem ${tandem} \\
        --dtd ${dtd} \\
        --out ${sample_id}.faceaway.tsv \\
        ${mate_landing} \\
        ${extra_args}
    """
}
