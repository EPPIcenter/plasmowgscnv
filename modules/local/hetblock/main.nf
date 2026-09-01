process HETBLOCK {
    tag "${sample_id}:${gene}"
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai), val(gene), val(chrom), val(rstart), val(rend), val(gstart), val(gend), val(bridge_gap), val(monoclonal), val(fws)
    tuple path(ref), path(fai)
    path trusted
    path blacklist

    output:
    tuple val(sample_id), val(gene), path("${sample_id}.${gene}.het_summary.tsv"), emit: summary
    tuple val(sample_id), val(gene), path("${sample_id}.${gene}.het_sites.tsv"),   emit: sites
    tuple val(sample_id), val(gene), path("${sample_id}.${gene}.het_block.bed"),    emit: block
    tuple val(sample_id), val(gene), path("${sample_id}.${gene}.het_block.subthreshold.bed"), emit: block_sub

    script:
    def extra_args    = task.ext.args ? task.ext.args : ''
    def trusted_arg   = trusted.name   != 'NO_TRUSTED_SITES.txt' ? "--trusted-sites ${trusted}" : ''
    def blacklist_arg = blacklist.name != 'NO_BLACKLIST.txt'     ? "--blacklist ${blacklist}"   : ''
    def mono_arg      = "--monoclonal ${monoclonal}" + (fws ? " --fws ${fws}" : '')
    def require_arg   = params.het_require_monoclonal ? '--require-monoclonal' : ''
    // PER-REGION bridging. Measured on 94 local BAMs, the right value is locus-specific and the two
    // loci disagree flatly: chr11dup wants 10 kb (consolidates 25/26 fractured carriers, no call
    // changes), CRT wants 0 (bridging there added 3-6 non-carriers to `present` and not one known
    // dup). A global setting would have to be wrong for one of them. Emitted BEFORE ext.args is
    // wrong -- argparse takes the LAST occurrence -- so ext.args must not carry --bridge-gap.
    def bridge_arg    = "--bridge-gap ${bridge_gap}"
    """
    python -m pf_cnv.hetblock \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --ref ${ref} \\
        --region ${chrom}:${rstart}-${rend} \\
        --gene-label ${gene} \\
        --gene-start ${gstart} \\
        --gene-end ${gend} \\
        --out-prefix ${sample_id}.${gene} \\
        ${trusted_arg} \\
        ${blacklist_arg} \\
        ${mono_arg} \\
        ${require_arg} \\
        ${bridge_arg} \\
        ${extra_args}
    """
}
