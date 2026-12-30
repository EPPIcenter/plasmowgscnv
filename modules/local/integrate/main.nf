/*
 * Genotypes from gCNV, hrp2/hrp3 deletion checks, and the final calls from all evidence lines.
 */

process GENOTYPE {
    tag "${sample_id}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv


    input:
    tuple val(sample_id), path(dcr), path(intervals_vcf), path(segments_vcf)
    path call_regions
    path breakpoints_tandem
    path breakpoints_dtd

    output:
    path "${sample_id}.gt.tsv",              emit: gt
    path "${sample_id}.amplicon_scores.tsv", emit: amplicon
    path "${sample_id}.gcnv_blocks.bed",     emit: gcnv_bed
    path "${sample_id}.gcnv_blocks.lowqual.bed", emit: gcnv_bed_lowqual

    script:
    def dtd = breakpoints_dtd.name != 'NO_FILE' ? "--breakpoints-dtd ${breakpoints_dtd}" : ''
    """
    bcftools query -f '%CHROM\\t%POS\\t%INFO/END\\t[%CN\\t%QS\\t%QA\\t%NP]\\n' ${segments_vcf} > ${sample_id}.segments.tsv
    python -m pf_cnv.genotype --sample ${sample_id} --segments ${sample_id}.segments.tsv \\
        --dcr ${dcr} --call-regions ${call_regions} \\
        --breakpoints-tandem ${breakpoints_tandem} ${dtd} \\
        --amplicon-ef-min ${params.amplicon_ef_min} \\
        --amplicon-ef-min-hyperamp ${params.amplicon_ef_min_hyperamp} \\
        --qs-dup ${params.genotype_qs_dup} \\
        --qs-del ${params.genotype_qs_del} \\
        --qc-marginal ${params.genotype_qc_marginal} \\
        --qc-hyperamp ${params.genotype_qc_hyperamp} \\
        --qc-hypoamp ${params.genotype_qc_hypoamp} \\
        --out-amplicon ${sample_id}.amplicon_scores.tsv \\
        --out ${sample_id}.gt.tsv

    # gCNV segments as BED6 in the format shared by blocks/ (see pf_cnv.blockbed). CN 1 is normal, 0 a
    # deletion and 2 or more a duplication. The score is QS and is not capped at 1000. The VCF start is
    # 1-based and BED is 0-based. A segment in the regions of several genes gets one row for each.
    awk -v s='${sample_id}' 'BEGIN{OFS="\\t"}
        NR==FNR {
          if (FNR==1) { for (i=1;i<=NF;i++) h[\$i]=i; next }
          if (\$1=="") next
          n++; g[n]=\$h["gene"]; gc[n]=\$h["chrom"];
          wa[n]=\$h["call_start"]+0; wb[n]=\$h["call_end"]+0;
          ga[n]=\$h["gene_start"]+0; gb[n]=\$h["gene_end"]+0; next
        }
        \$4=="." || \$4=="" { next }
        { cn=\$4+0; if (cn==1) next; type=(cn>1)?"dup":"del";
          rawqs=\$5+0; qs=(rawqs<0?0:rawqs);
          qa=\$6+0;
          bs=\$2-1; be=\$3; len=be-bs; hit=0;
          # Same quality cutoff as the genotyper. Segments below it go to a separate file. Do not use
          # apostrophes in this awk program: it is inside a single-quoted shell string.
          out=(rawqs>=qshi) ? hi : lo;
          for (i=1;i<=n;i++) {
            if (gc[i]!=\$1 || be<=wa[i] || bs>=wb[i]) continue;
            og=(be>ga[i] && bs<gb[i]) ? "TRUE" : "FALSE"; hit=1;
            print \$1, bs, be, s"|"g[i]"|"type"|overlaps_gene="og"|len="len"|cn="cn"|qs="rawqs"|qa="qa, qs, "+" > out
          }
          if (!hit)
            print \$1, bs, be, s"|outside_target|"type"|overlaps_gene=FALSE|len="len"|cn="cn"|qs="rawqs"|qa="qa, qs, "+" > out
        }' \\
        qshi=${params.gcnv_block_qs_high} \\
        hi=${sample_id}.gcnv_blocks.bed lo=${sample_id}.gcnv_blocks.lowqual.bed \\
        ${call_regions} ${sample_id}.segments.tsv
    # Nextflow needs both files, even if empty
    touch ${sample_id}.gcnv_blocks.bed ${sample_id}.gcnv_blocks.lowqual.bed
    """
}

process DELBREAK {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(sample_id), path(bam), path(bai)
    path call_regions
    path prep_manifest

    output:
    path "${sample_id}.delbreak.tsv", emit: delbreak

    script:
    // Optional prep label. sWGA weakens the duplication signal, so those samples get a lower cutoff.
    def prep = prep_manifest.name != 'NO_PREP.txt'
        ? "--prep-manifest ${prep_manifest} --swga-prep-pattern ${params.delbreak_swga_prep_pattern} --dup-frac-swga ${params.delbreak_dup_frac_swga}"
        : ''
    """
    python -m pf_cnv.delbreak --sample ${sample_id} --bam ${bam} --call-regions ${call_regions} \\
        --hrp3-del-window ${params.delbreak_hrp3_del_window} \\
        --hrp2-del-window ${params.delbreak_hrp2_del_window} \\
        --chr11-dup-window ${params.delbreak_chr11_dup_window} \\
        --chr5-dup-window ${params.delbreak_chr5_dup_window} \\
        --paralog-chr13 ${params.delbreak_paralog_chr13} \\
        --chr5-partner ${params.delbreak_chr5_partner} \\
        --del-frac ${params.delbreak_del_frac} --dup-frac ${params.delbreak_dup_frac} \\
        --min-covered-frac ${params.delbreak_min_covered_frac} \\
        --baseline-offset-far ${params.delbreak_baseline_offset_far} \\
        --baseline-offset-near ${params.delbreak_baseline_offset_near} \\
        ${prep} \\
        --out ${sample_id}.delbreak.tsv
    """
}

process DELBREAK_COHORT {
    tag 'delbreak_cohort'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/integrate", mode: params.publish_dir_mode

    input:
    path delbreaks, stageAs: 'db/*'
    path cohort_manifest

    output:
    path 'cohort.delbreak.tsv', emit: delbreak

    script:
    // Compares each sample with others of the same prep, because the ratio also depends on the library. It
    // can only confirm an unclear mechanism, never undo a call.
    def manifest = cohort_manifest.name != 'NO_MANIFEST.txt' ? "--cohort-manifest ${cohort_manifest}" : ''
    """
    python -m pf_cnv.delbreak_cohort --delbreak db \
        ${manifest} \
        --rel-dup-frac ${params.delbreak_rel_dup_frac} \
        --min-covered-frac ${params.delbreak_min_covered_frac} \
        --del-frac ${params.delbreak_del_frac} \
        --paralog-label ${params.delbreak_paralog_chr13} \
        --out cohort.delbreak.tsv
    """
}


process INTEGRATE {
    tag 'integrate'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/integrate", mode: params.publish_dir_mode

    input:
    path genotypes,  stageAs: 'gt/*'
    path hetsummaries, stageAs: 'het/*'
    path faceaways,  stageAs: 'fa/*'
    path naivecov_summary
    path delbreaks, stageAs: 'db/*'
    path delbreak_rrnas, stageAs: 'dbr/*'
    path amplicons, stageAs: 'amp/*'
    path covscan_loci
    path microdup
    path call_regions
    path extra_regions

    output:
    path 'calls.tsv',            emit: calls
    path 'evidence.tsv',         emit: evidence
    path 'breakpoints.tsv',      emit: breakpoints
    path 'amplicon_scores.tsv',  emit: amplicon_scores

    script:
    // Every input is optional: a placeholder file means that line did not run.
    def gt_arg  = genotypes.name   != 'NO_GT.txt'  ? '--genotype gt'   : ''
    def md_arg  = microdup.name    != 'NO_MICRODUP.txt' ? "--microdup ${microdup}" : ''
    def het_arg = hetsummaries.name != 'NO_HET.txt' ? '--hetblock het' : ''
    def fa_arg  = faceaways.name   != 'NO_FA.txt'  ? '--faceaway fa'   : ''
    def nc_arg  = naivecov_summary.name != 'NO_NC.txt' ? "--naivecov ${naivecov_summary}" : ''
    def db_arg  = delbreaks.name != 'NO_DB.txt' ? '--delbreak db' : ''
    def amp_arg = amplicons.name != 'NO_AMP.txt' ? '--amplicon amp' : ''
    def cs_arg  = covscan_loci.name != 'NO_CS.txt' ? "--covscan ${covscan_loci}" : ''
    def dbr_arg = delbreak_rrnas.name != 'NO_DB_RRNA.txt' ? '--delbreak-rrna dbr' : ''
    // only rows with emit_call=1 get their own row in calls.tsv
    def xr_arg  = extra_regions.name != 'NO_EXTRA_REGIONS.txt' ? "--extra-regions ${extra_regions}" : ''
    """
    python -m pf_cnv.integrate ${gt_arg} ${md_arg} ${het_arg} ${fa_arg} ${nc_arg} ${db_arg} ${amp_arg} ${cs_arg} \\
        ${dbr_arg} ${xr_arg} \\
        --call-regions ${call_regions} \\
        --faceaway-proportion-threshold ${params.faceaway_proportion_threshold} \\
        --faceaway-min-reads ${params.faceaway_min_reads} \\
        --het-cov-overlap-flank ${params.het_cov_overlap_flank} \\
        --covscan-min-null-weight ${params.covscan_min_null_weight} \\
        --outdir .

    # Nextflow needs this file, even without amplicon scores
    [ -f amplicon_scores.tsv ] || printf 'sample\\ttarget_gene\\tbreakpoint_id\\televation_fraction\\trank\\n' > amplicon_scores.tsv
    """
}
