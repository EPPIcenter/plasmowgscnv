/*
 * De-novo everted-pair (tandem junction) discovery over coverage-discovered blocks.
 *
 * The curated-breakpoint faceaway line reaches only ~42% recall against gCNV copy number, and
 * 8 of its 14 missed carriers have ZERO everted evidence at ANY catalogued breakpoint -- the
 * junction is not in the catalogue at all, so no threshold recovers them. This searches the
 * blocks the coverage lines already found instead of a fixed list. See src/pf_cnv/evertedscan.py.
 *
 * Runs on every sample, but a candidate from a covscan `swga_like` library is reported with
 * discovery_call=0 (sWGA everted background is 2.4x higher); the module itself needs no gate,
 * the scanner reads covscan's coverage_class.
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
 * Coverage confirmation for the junctions EVERTEDSCAN proposed. Consumes the per-sample mosdepth
 * COVERAGE the run already produced -- not covscan's calls -- so there is no DAG cycle even though
 * evertedscan itself consumes covscan's blocks. Writes a verdict column; changes no call.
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
