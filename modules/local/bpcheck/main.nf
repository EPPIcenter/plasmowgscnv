process BPCHECK {
    tag 'breakpoint_assets'
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path tandem
    path dtd

    output:
    path 'bpcheck.log', emit: log

    script:
    """
    python -m pf_cnv.bpcheck --tandem ${tandem} --dtd ${dtd} 2> bpcheck.log
    cat bpcheck.log >&2
    """
}
