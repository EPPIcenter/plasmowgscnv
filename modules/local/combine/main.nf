/*
 * Combine per-sample files into one file for the cohort. Every row already names its sample.
 *
 * Included once per output under an alias (COLLATE_TSV as COLLATE_FACEAWAY, ...), with publishDir set in
 * conf/modules.config. A name ending in `.gz` is compressed.
 */

process COLLATE_TSV {
    // Keeps one header and skips empty parts. Always writes an output file.
    tag "${out_name}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    val out_name
    path parts, stageAs: 'parts/*'

    output:
    path out_name

    script:
    def name = out_name.toString()
    def gz   = name.endsWith('.gz')
    def raw  = gz ? name[0..-4] : name
    // One redirect for the whole loop, because the shell runs with noclobber and cannot write a file twice.
    //
    // Stops if the parts have different columns, which would otherwise give a silently misaligned table.
    """
    hdr=0
    first=""
    for f in parts/*; do
        [ -s "\$f" ] || continue
        h=\$(head -n1 "\$f")
        if [ "\$hdr" = 0 ]; then
            first="\$h"
            printf '%s\\n' "\$h"
            hdr=1
        elif [ "\$h" != "\$first" ]; then
            echo "ERROR: ${name} header mismatch in \$f" >&2
            echo "  expected: \$first" >&2
            echo "  found:    \$h" >&2
            exit 1
        fi
        tail -n +2 "\$f"
    done > ${raw}
    ${gz ? "gzip -f ${raw}" : ''}
    """
}

process COLLATE_BED {
    // BED files have no header, so this is a plain `cat`. The result may be empty.
    tag "${out_name}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    val out_name
    path parts, stageAs: 'parts/*'

    output:
    path out_name

    script:
    def name = out_name.toString()
    def gz   = name.endsWith('.gz')
    def raw  = gz ? name[0..-4] : name
    """
    for f in parts/*; do
        [ -s "\$f" ] || continue
        cat "\$f"
    done > ${raw}
    ${gz ? "gzip -f ${raw}" : ''}
    """
}
