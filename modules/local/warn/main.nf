/*
 * WARNINGS -- one file, at the top of the results dir, listing every input or sample a line could
 * not process. Fed by the per-line status tables (gcnv_status.tsv, delly_status.tsv, ...), each of
 * which carries a row for EVERY sample so "nothing was skipped" is a positive statement.
 *
 * It exists because those tables are per-line and easy to miss: a reader should not have to know
 * which lines can skip a sample, or where each one puts its table, to discover that an input was
 * unusable. Written even when there are no issues, and says so -- a clean run should look clean
 * rather than empty.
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
