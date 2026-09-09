/*
 * Phase 3: rule-based coverage genotyper + truth-table integration + panel-of-normals.
 */

process GENOTYPE {
    tag "${sample_id}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    // per-sample outputs are NOT published individually: the gCNV block BEDs are folded into
    // blocks/gcnv/gcnv_blocks.bed by COLLATE_GCNV_BLOCKS, and the amplicon scores are folded into
    // integrate/amplicon_scores.tsv by INTEGRATE. Both are still staged for those downstream steps.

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

    # gCNV dup/del segments as BED6 (same convention as the het / naivecov block BEDs), so the three
    # coverage lines can be intersected/plotted together. Ploidy is 1 (Pf): CN=1 is normal, CN=0 a
    # deletion, CN>=2 a duplication. BED is 0-based half-open; VCF POS is 1-based, INFO/END inclusive.
    # name = sample|CN<n>|<dup|del>|QS<raw>; score = QS, UNCAPPED (may exceed BED's 1000 max on
    # purpose, so the true QS survives; QS is also in the name). strand always '+'. Empty file if none.
    # Shared blocks/ schema -- see pf_cnv.blockbed. gCNV segments previously carried NO locus and
    # NO gene relationship, so a reader could not tell a CN2 segment over MDR1 from one in a
    # subtelomeric repeat. call_regions is read first (it is already staged for the genotyper), and
    # a segment matching several adjacent genes (plasmepsin2/3) emits one row EACH.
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
          # QS >= qshi is the SAME bar the genotyper applies (as did the published Pf8 methods
          # before it), so the split matches how these segments are actually called rather than
          # inventing a threshold. Low-QS segments are not deleted -- they go to their own track,
          # because they are 95% of the volume and burying the real calls among them is the
          # problem. NOTE: keep this whole awk program free of apostrophes -- it sits inside a
          # shell single-quoted string, so one stray quote truncates the program mid-parse.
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
    # both tracks must exist even when empty, or publishing fails on a missing path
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
    // OPTIONAL prep label. sWGA attenuates a 2x gain toward the noise floor (matched strain pairs:
    // chr11 1.737 -> 0.82), so an absolute threshold set on WGS cannot fire there. Never required --
    // with no manifest every sample keeps the WGS threshold, which errs toward missed calls.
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
    // The chr11 duplication that confirms a 13-11++ hrp3 deletion is scored per-sample against a
    // local baseline, which is right for WGS but threshold-fragile: HB3-02 (a true deletion) came
    // in at 1.445 against a dup_frac of 1.5 and was left indeterminate purely for being a
    // lower-depth library. Scored against what a one-copy chr11 looks like in its own prep group
    // it is 1.61 and calls correctly. This step only ever PROMOTES an indeterminate -- it cannot
    // demote a confirmed call, and it cannot rescue a window that failed the coverage guard.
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
    // gCNV is NO LONGER REQUIRED. integrate builds its sample universe as the UNION over every
    // line, and every gCNV-derived field degrades to empty rather than erroring, so a run with
    // --run_gcnv false still produces calls.tsv from covscan + het + faceaway + naivecov +
    // delbreak + microdup. That matters on a real cohort: covscan alone carries a lot, and the
    // small-cohort case where gCNV is the weakest is exactly where it used to take everything
    // else down with it.
    def gt_arg  = genotypes.name   != 'NO_GT.txt'  ? '--genotype gt'   : ''
    def md_arg  = microdup.name    != 'NO_MICRODUP.txt' ? "--microdup ${microdup}" : ''
    def het_arg = hetsummaries.name != 'NO_HET.txt' ? '--hetblock het' : ''
    def fa_arg  = faceaways.name   != 'NO_FA.txt'  ? '--faceaway fa'   : ''
    def nc_arg  = naivecov_summary.name != 'NO_NC.txt' ? "--naivecov ${naivecov_summary}" : ''
    def db_arg  = delbreaks.name != 'NO_DB.txt' ? '--delbreak db' : ''
    def amp_arg = amplicons.name != 'NO_AMP.txt' ? '--amplicon amp' : ''
    def cs_arg  = covscan_loci.name != 'NO_CS.txt' ? "--covscan ${covscan_loci}" : ''
    def dbr_arg = delbreak_rrnas.name != 'NO_DB_RRNA.txt' ? '--delbreak-rrna dbr' : ''
    // extra_regions carries the add-on loci; only its emit_call=1 rows become calls.tsv rows.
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

    # the scorer only writes amplicon_scores.tsv when --amplicon is given; guarantee the emit target
    # exists (empty header) so the channel is always satisfiable when no amplicon inputs were staged.
    [ -f amplicon_scores.tsv ] || printf 'sample\\ttarget_gene\\tbreakpoint_id\\televation_fraction\\trank\\n' > amplicon_scores.tsv
    """
}

process PON {
    tag 'panel_of_normals'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/pon", mode: params.publish_dir_mode

    input:
    path features

    output:
    path 'pon_recurrence.tsv', emit: recurrence
    path 'pon_blacklist.bed',  emit: blacklist

    script:
    """
    python -m pf_cnv.pon --features ${features} --threshold ${params.pon_max_recurrence_frac} \\
        --pad ${params.pon_merge_pad} \\
        --out-recurrence pon_recurrence.tsv --out-blacklist pon_blacklist.bed
    """
}
