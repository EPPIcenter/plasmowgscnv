/*
 * Search the depth blocks for tandem junctions, including ones that are not in the curated breakpoint list.
 * In samples with sWGA-like coverage, junctions are listed with discovery_call=0.
 */

process EVERTEDSCAN {
    tag "${sample_id}"
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai)
    path blocks, stageAs: 'blocks/*'
    path covscan_samples
    path blacklist
    path tandem
    path paralog_genes
    path gff

    output:
    tuple val(sample_id), path("${sample_id}.everted.tsv"), emit: junctions

    script:
    def extra_args = task.ext.args ?: ''
    def cov = covscan_samples.name == 'EMPTY_FILE.txt' ? '' : "--covscan-samples ${covscan_samples}"
    def bl  = blacklist.name == 'EMPTY_FILE.txt' ? '' : "--blacklist ${blacklist}"
    def gf  = gff.name == 'EMPTY_FILE.txt' ? '' : "--genes ${gff}"
    """
    python -m pf_cnv.evertedscan \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --blocks blocks/* \\
        ${cov} \\
        ${bl} \\
        --tandem ${tandem} \\
        --paralog-genes ${paralog_genes} \\
        ${gf} \\
        --out ${sample_id}.everted.tsv \\
        ${extra_args}
    """
}


/*
 * Check whether read depth agrees with each junction. Adds a verdict; changes no call.
 */
process EVERTED_CONFIRM {
    tag 'everted_confirm'
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path junctions
    path regions, stageAs: 'cov/*'

    output:
    path 'everted_confirm.tsv', emit: confirm

    script:
    def extra_args = task.ext.args ?: ''
    """
    python -m pf_cnv.footprint_confirm \\
        --junctions ${junctions} \\
        --regions cov/* \\
        --out everted_confirm.tsv \\
        ${extra_args}
    """
}
