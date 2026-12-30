/*
 * Write README.md in the results directory: the output layout, the pipeline version and the code revision.
 */
process PUBLISH_README {
    tag 'results_readme'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}", mode: params.publish_dir_mode

    input:
    path template, stageAs: 'results_README.md'
    val version
    val revision

    output:
    path 'README.md'

    script:
    def code = revision ? " (code: `${revision}`)" : ''
    """
    # the version goes straight under the title
    {
        head -n 1 results_README.md
        printf '\\n%s\\n' '**Made with plasmowgscnv ${version}**${code}'
        tail -n +2 results_README.md
    } > README.md
    """
}
