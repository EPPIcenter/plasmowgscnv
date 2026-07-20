/*
 * Publish a static README.md to the results root, explaining the output layout. Runs once per run
 * (regardless of which lines are enabled) so every results directory is self-documenting.
 */
process PUBLISH_README {
    tag 'results_readme'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
    path template, stageAs: 'results_README.md'

    output:
    path 'README.md'

    script:
    """
    cp -L results_README.md README.md
    """
}
