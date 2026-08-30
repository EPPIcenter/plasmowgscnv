/*
 * Delly structural-variant discovery (OPTIONAL secondary line), restricted to Core.
 *
 * Guardrails baked in (see docs/README.md truth table + src/pf_cnv/delly.py):
 *   - runs only over Core (the non-Core regions are handed to `delly -x`), where the coverage
 *     and het lines already operate, so subtelomere/hypervariable sWGA chimeras are skipped;
 *   - foregrounds translocations (BND), which survive sWGA better than intra-chromosomal
 *     DUP/INV chimeras;
 *   - never trusted on its own -- the summary emits a per-sample sWGA-artifact flag so a user
 *     can ignore Delly for degraded (e.g. known-sWGA) samples.
 *
 * Flow: DELLY_EXCLUDE (once) -> DELLY_CALL (per sample) -> DELLY_SUMMARY (per sample)
 *       -> DELLY_COLLATE (cohort).
 */

// Build a Delly-local reference carrying EVERY interchangeable mitochondrion name, so a cohort
// spanning both reference eras (Pf_M76611 vs Pf3D7_MIT_v3 -- same 5967 bp sequence) runs in one
// pass without the user prepping a reference. Only the missing alias(es) are appended (sequence
// copied from whichever mito name is already present); the duplicate contig is excluded from
// calling anyway (delly_exclude_contigs), so it is inert -- it exists only to pass Delly's
// "BAM @SQ contig must be present in the reference" check. Runs ONCE; used for the Delly step ONLY
// (the rest of the pipeline keeps --genome_fnp). Toggle with delly_auto_dual_mito.
process DELLY_REF {
    tag 'delly_ref'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple path(ref), path(fai)

    output:
    tuple path('delly_ref.fasta'), path('delly_ref.fasta.fai'), emit: ref

    script:
    def aliases = (params.delly_mito_aliases ?: []).join(' ')
    """
    cp ${ref} delly_ref.fasta
    # source the mito sequence from whichever alias is already present in the reference
    src=""
    for n in ${aliases}; do
        if cut -f1 ${fai} | grep -qx "\$n"; then src="\$n"; break; fi
    done
    for n in ${aliases}; do
        if cut -f1 ${fai} | grep -qx "\$n"; then
            :  # alias already present -- nothing to add
        elif [ -n "\$src" ]; then
            echo "delly_ref: appending mitochondrion as \$n (from \$src)" >&2
            samtools faidx ${ref} "\$src" | sed "1s/.*/>\$n/" >> delly_ref.fasta
        else
            echo "delly_ref: WARN no mito alias present to source \$n from; leaving as-is" >&2
        fi
    done
    samtools faidx delly_ref.fasta
    """
}

// Build the `delly -x` exclude BED: everything that is NOT Core, restricted to the organism
// contigs. Same builder the gCNV core-mask uses (src/pf_cnv/exclude.py), cut to the 3 columns
// Delly's region parser expects.
process DELLY_EXCLUDE {
    tag 'delly_exclude'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path regions_class
    path fai

    output:
    path 'delly_noncore_exclude.bed', emit: exclude

    script:
    def contigs = params.target_contigs.join(',')
    // Circular organelles (mito/apicoplast) excluded ENTIRELY -- Delly's linear breakpoint model
    // cannot handle circular topology (origin-spanning reads mimic translocations/inversions).
    def excl = params.delly_exclude_contigs ?: []
    def excl_arg = excl ? "--exclude-whole ${excl.join(',')} --fai ${fai}" : ''
    """
    python -m pf_cnv.exclude --regions ${regions_class} --mode exclude \\
        --contigs ${contigs} ${excl_arg} --out delly_noncore_exclude.4col.bed
    cut -f1-3 delly_noncore_exclude.4col.bed > delly_noncore_exclude.bed
    """
}

process DELLY_CALL {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_delly
    container params.container_delly

    input:
    tuple val(sample_id), path(bam), path(bai)
    tuple path(ref), path(fai)
    path exclude

    output:
    // Native Delly BCF. The BCF->VCF.gz conversion is deferred to DELLY_SUMMARY, which runs in the
    // pf_cnv container -- the delly biocontainer ships delly ONLY (no bcftools), so converting here
    // fails under -profile docker even though it works under conda (envs/delly.yml bundles bcftools).
    tuple val(sample_id), path("${sample_id}.delly.bcf"), emit: bcf

    script:
    def extra_args = task.ext.args ? task.ext.args : ''
    """
    export OMP_NUM_THREADS=${task.cpus}
    # Delly requires every BAM @SQ contig to be present in --genome_fnp (same rule as GATK gCNV) and
    # exits non-zero otherwise; the `-x` exclude does NOT relax that check. FAIL LOUDLY on any Delly
    # error rather than masking it as a silently-empty result -- with an actionable hint for the
    # common mixed-reference (mitochondrion rename) case. A BAM that simply has no SVs still exits 0
    # with a header-only BCF (contig lines present), handled by the normal path below.
    if ! delly call -g ${ref} -x ${exclude} -q ${params.delly_map_qual} \\
            -o ${sample_id}.delly.bcf ${bam} ${extra_args} 2> delly_call.err; then
        cat delly_call.err >&2
        if grep -q 'NOT present in your reference' delly_call.err; then
            echo "ERROR ${sample_id}: a BAM contig is absent from the reference (${ref}). Mixed-reference cohort (mitochondrion rename)? Build a superset reference carrying both mito names with bin/build_dual_mito_ref.sh and point --genome_fnp at it -- see docs/README.md 'Mixed-reference cohorts'." >&2
        fi
        exit 1
    fi
    cat delly_call.err >&2
    """
}

process DELLY_SUMMARY {
    tag "${sample_id}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bcf)

    output:
    tuple val(sample_id), path("${sample_id}.delly.vcf.gz"), path("${sample_id}.delly.vcf.gz.tbi"), emit: vcf
    tuple val(sample_id), path("${sample_id}.delly_summary.tsv"),        emit: summary
    tuple val(sample_id), path("${sample_id}.delly_events.tsv"),         emit: events
    tuple val(sample_id), path("${sample_id}.delly_translocations.tsv"), emit: translocations
    tuple val(sample_id), path("${sample_id}.delly_svs.tsv"),            emit: svs
    tuple val(sample_id), path("${sample_id}.delly.bed"),                emit: bed

    script:
    def extra_args = task.ext.args ? task.ext.args : ''
    """
    # Convert Delly's native BCF to bgzipped+indexed VCF here (pf_cnv container HAS bcftools; the
    # delly container does not -- see DELLY_CALL). The .vcf.gz is published as the delly SV record.
    bcftools view -Oz -o ${sample_id}.delly.vcf.gz ${bcf}
    bcftools index -t ${sample_id}.delly.vcf.gz

    python -m pf_cnv.delly summarize \\
        --sample ${sample_id} \\
        --vcf ${sample_id}.delly.vcf.gz \\
        --out-summary ${sample_id}.delly_summary.tsv \\
        --out-events ${sample_id}.delly_events.tsv \\
        --out-translocations ${sample_id}.delly_translocations.tsv \\
        --out-svs ${sample_id}.delly_svs.tsv \\
        --out-bed ${sample_id}.delly.bed \\
        ${extra_args}
    """
}

process DELLY_COLLATE {
    tag 'delly_collate'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path summaries, stageAs: 'summary_*.tsv'
    path events,    stageAs: 'events_*.tsv'
    path prep_manifest

    output:
    path 'delly_summary.tsv',   emit: summary
    path 'delly_recurrent.tsv', emit: recurrent

    script:
    // OPTIONAL coverage-uniformity label (covscan_coverage_class.tsv). Delly's signal degrades on
    // an uneven library: the inverted-chimera flood swamps intra-chromosomal DUP/INV, while
    // inter-chromosomal BND survive because a single local chimera cannot produce one. So
    // swga_like samples are scoped to translocations only. sWGA is the usual cause of that
    // phenotype but not the only one, which is why the label names the coverage, not the protocol.
    // Without a label each sample is scoped by this line's own INV-flood flag alone.
    def prep = prep_manifest.name != 'NO_PREP.txt' ? "--prep-manifest ${prep_manifest}" : ''
    def extra_args = task.ext.args ? task.ext.args : ''
    """
    python -m pf_cnv.delly collate \\
        ${prep} \\
        --summaries ${summaries} \\
        --events ${events} \\
        --out-summary delly_summary.tsv \\
        --out-recurrent delly_recurrent.tsv \\
        ${extra_args}
    """
}
