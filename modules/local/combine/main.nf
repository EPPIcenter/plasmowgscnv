/*
 * Generic per-sample -> cohort concatenators. Every per-sample (or per-sample x gene) TSV/BED this
 * pipeline emits already carries its own `sample` (and `gene`) identity column(s), so folding a
 * cohort down to ONE tidy file is a header-once concat -- the same trick COMBINE_DCR / DELLY_COLLATE
 * already use, factored out here so each evidence line publishes a single summary instead of N
 * per-sample files (file-count blows up on large cohorts otherwise).
 *
 * Both processes are meant to be `include`d under a per-line alias (COLLATE_TSV as COLLATE_FACEAWAY,
 * ...), with the output filename passed in and publishDir set per-alias in conf/modules.config. The
 * output name may end in `.gz` to request gzip (used for the larger per-site tables).
 */

process COLLATE_TSV {
    // Concatenate headered TSVs: keep the header from the first non-empty part, append the data
    // rows (tail +2) of every part. Empty parts (a line that produced no rows for a sample) are
    // skipped; the output is always created even if every part was empty.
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
    // Build the file in ONE pass, redirecting the whole loop's stdout, so nothing is re-truncated
    // (the process shell runs with `noclobber`, which makes a second `>` onto an existing file
    // fail). The single redirect creates ${raw} even when every part is empty.
    """
    hdr=0
    for f in parts/*; do
        [ -s "\$f" ] || continue
        if [ "\$hdr" = 0 ]; then head -n1 "\$f"; hdr=1; fi
        tail -n +2 "\$f"
    done > ${raw}
    ${gz ? "gzip -f ${raw}" : ''}
    """
}

process COLLATE_BED {
    // Concatenate headerless BED6 tracks: the per-sample identity already lives in the BED `name`
    // column (e.g. `sample|gene|...`), so this is a plain cat of non-empty parts. Output can be an
    // empty file (no blocks called anywhere), which is a valid empty BED.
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
    // One-pass cat, redirecting the whole loop (see COLLATE_TSV: the shell runs `noclobber`). The
    // single redirect creates ${raw} even when every part is empty (a valid empty BED).
    """
    for f in parts/*; do
        [ -s "\$f" ] || continue
        cat "\$f"
    done > ${raw}
    ${gz ? "gzip -f ${raw}" : ''}
    """
}
