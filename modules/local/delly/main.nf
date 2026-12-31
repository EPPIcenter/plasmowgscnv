/*
 * Structural variants with Delly: an optional report that no call depends on. See docs/DELLY.md.
 *
 * Searches the core genome only, and flags samples with the many false inversions typical of sWGA.
 */

// Delly stops if a BAM has a contig that the reference lacks, and the mitochondrion has two names in use.
// Build a copy of the reference with both names, for Delly only. The mitochondrion is not searched.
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

// BED of regions Delly should skip: everything outside the core genome.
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
    // Skip the circular genomes completely: reads that cross the start look like rearrangements.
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
    // BCF, because the Delly container has no bcftools to convert it. Optional, because a sample that times
    // out has none; the status table still lists it.
    tuple val(sample_id), path("${sample_id}.delly.bcf"), emit: bcf, optional: true
    path "${sample_id}.delly_status.tsv", emit: status

    script:
    def extra_args = task.ext.args ? task.ext.args : ''
    """
    export OMP_NUM_THREADS=${task.cpus}
    printf 'sample\tdelly_status\tnote\n' > ${sample_id}.delly_status.tsv
    # Any other Delly error stops the task, with a hint if a contig is missing from the reference.
    #
    # Time limit: sWGA libraries can have millions of odd read pairs, and Delly may take many hours on them.
    # GNU `timeout` exits with 124 and the busybox version in the Delly container with 143, so accept both.
    TO=""
    if command -v timeout >/dev/null 2>&1; then
        TO="timeout ${params.delly_timeout}"
    else
        echo "WARN ${sample_id}: no 'timeout' command on PATH -- delly runs UNBOUNDED. A pathological sWGA sample can hang the run; install coreutils in the delly environment." >&2
    fi
    rc=0
    \$TO delly call -g ${ref} -x ${exclude} -q ${params.delly_map_qual} -t ${params.delly_svtype} \\
            -o ${sample_id}.delly.bcf ${bam} ${extra_args} 2> delly_call.err || rc=\$?
    if [ -n "\$TO" ] && { [ "\$rc" -eq 124 ] || [ "\$rc" -eq 143 ]; }; then
        rm -f ${sample_id}.delly.bcf
        printf '%s\tno_call_timeout\tdelly exceeded --delly_timeout (${params.delly_timeout}); no SV call was made for this sample. Raise --delly_timeout to allow it more time, or leave it excluded -- sWGA/phi29 libraries are the usual cause and their Delly signal is unreliable regardless.\n' \\
            ${sample_id} >> ${sample_id}.delly_status.tsv
        echo "WARN ${sample_id}: delly call exceeded ${params.delly_timeout} -- reported as no_call_timeout in delly_status.tsv. No SV call was made; raise --delly_timeout to allow more time." >&2
        cat delly_call.err >&2
        exit 0
    fi
    # Delly needs enough proper pairs to estimate the insert size. A sample without them fails every time,
    # so report it as not called rather than retrying.
    if [ "\$rc" -ne 0 ] && grep -q 'not enough data to estimate library parameters' delly_call.err; then
        rm -f ${sample_id}.delly.bcf
        printf '%s\tno_call_insufficient_data\tdelly could not estimate insert-size parameters for this library (too few properly-paired reads); no SV call was made. This is a property of the sample, not a run error -- delly is optional and standalone, so the sample is simply absent from the delly report.\n' \\
            ${sample_id} >> ${sample_id}.delly_status.tsv
        echo "WARN ${sample_id}: delly could not estimate library parameters (too few properly-paired reads) -- reported as no_call_insufficient_data in delly_status.tsv." >&2
        cat delly_call.err >&2
        exit 0
    fi
    if [ "\$rc" -ne 0 ]; then
        cat delly_call.err >&2
        if grep -q 'NOT present in your reference' delly_call.err; then
            echo "ERROR ${sample_id}: a BAM contig is absent from the reference (${ref}). Mixed-reference cohort (mitochondrion rename)? Build a superset reference carrying both mito names with bin/build_dual_mito_ref.sh and point --genome_fnp at it -- see docs/README.md 'Mixed-reference cohorts'." >&2
        fi
        exit 1
    fi
    printf '%s\tok\t\n' ${sample_id} >> ${sample_id}.delly_status.tsv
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
    path call_regions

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
    # this container has bcftools; the Delly one does not
    bcftools view -Oz -o ${sample_id}.delly.vcf.gz ${bcf}
    bcftools index -t ${sample_id}.delly.vcf.gz

    python -m pf_cnv.delly summarize \\
        --sample ${sample_id} \\
        --call-regions ${call_regions} \\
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
    // Optional coverage label. In samples with sWGA-like coverage, only translocations are reported.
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
