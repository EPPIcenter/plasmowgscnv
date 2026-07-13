process FWS {
    tag "${sids.size()} samples"
    label 'process_medium'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    val sids
    path bams
    path bais
    tuple path(ref), path(fai)
    path trusted
    path call_regions

    output:
    path 'fws.tsv', emit: fws

    script:
    // sids and bams are in the same (sorted) order -> AD columns align positionally.
    // Fws is computed over ALL trusted loci EXCEPT the CNV call windows (a CNV there would
    // inflate within-sample heterozygosity and artificially depress Fws).
    def bam_names = bams.collect { it.name }.join(' ')
    def sid_names = sids.join(' ')
    """
    printf '%s\\n' ${bam_names} > bamlist.txt
    printf '%s\\n' ${sid_names} > samples.txt

    bcftools mpileup -B -q ${params.het_mpileup_q} -Q ${params.het_mpileup_Q} \\
        -d ${params.het_mpileup_max_depth} -a FORMAT/AD -f ${ref} -R ${trusted} -b bamlist.txt -Ou \\
      | bcftools norm -m- -f ${ref} -Ou \\
      | bcftools view -e 'ALT="."' -Ou \\
      | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' > ad_table.tsv

    python -m pf_cnv.fws --ad-table ad_table.tsv --samples samples.txt \\
        --min-depth ${params.fws_min_depth} --n-bins ${params.fws_n_bins} \\
        --monoclonal-threshold ${params.fws_monoclonal_threshold} \\
        --exclude-call-regions ${call_regions} --out fws.tsv
    """
}
