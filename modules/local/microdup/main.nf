/*
 * Sub-kilobase tandem duplications (currently the GCH1 promoter, ~437 bp).
 *
 * WHY THIS IS NOT A FOOTPRINT. The event is smaller than one covscan window (500 bp), 14x below
 * --covscan_fine_min_span and 46x below --covscan_min_span, so every footprint consumer averages
 * it away; via faceaway the old catalogue row fired in ~half of all samples. The row was therefore
 * DELETED from assets/breakpoints_tandem.onebased.tsv (2026-09-08) rather than left at use=0, and
 * the locus now lives only in assets/microdup_regions.onebased.tsv. See docs/METHODS.md.
 *
 * TWO RULES KEEP THE NEIGHBOURING WHOLE-GENE GCH1 AMPLIFICATIONS OUT, both measured on the global
 * monoclonal 602 cohort: the junction is judged as a FRACTION of the clipped reads when it is the
 * only signal (--min-junction-frac 0.10; PfGCH1_dup_8 shares this unit's left breakpoint to within
 * 4 bp and its carriers clip heavily at our edge), and the cohort z ALONE can only ever reach
 * `ambiguous`, never a dup call. See docs/METHODS.md.
 *
 * TWO STAGES, because the null is the hard part. MICRODUP is per-sample and entirely null-free
 * (edge steps and junction-spanning reads from that sample's own BAM), so carrier prevalence cannot
 * touch it. MICRODUP_COHORT then seeds its null from the samples MICRODUP called likely-neutral,
 * PER CLUSTER, and falls back to a lowest-mode baseline when carriers are the majority. That
 * matters here more than anywhere: the GCH1 promoter duplication runs ~97% in Malawi and read 83%
 * on the 24-sample IMMERSE Uganda set, and at that prevalence a cohort-median null IS the
 * duplicated state.
 */

process MICRODUP {
    tag "${sample_id}"
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai)
    path regions
    path genome

    output:
    tuple val(sample_id), path("${sample_id}.microdup.tsv"), emit: microdup

    script:
    def extra_args = task.ext.args ?: ''
    // The reference is REQUIRED, unlike most per-sample lines: the junction test compares a read's
    // clipped bases against the sequence at the opposite edge, and without that check a raw clip
    // pileup is not evidence -- two repeat boundaries 40-90 bp from the real GCH1 junction carry
    // 19-23 clipped reads per sample in carriers AND non-carriers alike.
    """
    python -m pf_cnv.microdup \\
        --sample ${sample_id} \\
        --bam ${bam} \\
        --fasta ${genome} \\
        --regions ${regions} \\
        --out ${sample_id}.microdup.tsv \\
        ${extra_args}
    """
}

process MICRODUP_COHORT {
    tag 'microdup_cohort'
    label 'process_single'

    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/microdup", mode: params.publish_dir_mode

    input:
    path per_sample, stageAs: 'per_sample/*'
    path manifest

    output:
    path 'microdup.tsv', emit: microdup

    script:
    def extra_args = task.ext.args ?: ''
    // The manifest is passed whenever one exists and is worth insisting on: coverage bias is a
    // property of library prep, and the single-copy level of a small AT-rich feature differs
    // between clusters by more than the event being measured (2.8x across three clusters at CRT).
    // Without it the module scores every sample as one group and says so on stderr.
    def man = manifest.name != 'NO_MANIFEST.txt' ? "--cohort-manifest ${manifest}" : ''
    """
    python -m pf_cnv.microdup_cohort \\
        --per-sample per_sample \\
        ${man} \\
        --out microdup.tsv \\
        ${extra_args}
    """
}
