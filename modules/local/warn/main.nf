/*
 * One WARNINGS file for the whole run, listing every sample or input that a line could not process. Each
 * line's status table has a row for every sample, so a clean run can say that nothing was skipped.
 */
process WARNINGS_REPORT {
    tag 'warnings'
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
    path status, stageAs: 'status/*'

    output:
    path 'WARNINGS', emit: warnings

    script:
    """
    python -m pf_cnv.warn --status ${status} --out WARNINGS
    """
}
