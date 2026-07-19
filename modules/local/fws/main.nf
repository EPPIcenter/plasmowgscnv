/*
 * Fws within-host diversity, sharded by genomic region.
 *
 * The joint mpileup over the whole cohort is the bottleneck and bcftools mpileup's core is
 * single-threaded (--threads only helps BGZF I/O, and we pipe -Ou), so region sharding -- not
 * threads -- is the way to parallelise. FWS_SHARD_SITES splits the trusted-sites BED into N
 * contiguous chunks; FWS_MPILEUP runs the mpileup->norm->view->query pipeline per chunk in
 * parallel (identical bam column order across every shard, so the partial AD tables just
 * concatenate); FWS_COMPUTE concatenates them and runs the single pf_cnv.fws reduction, which
 * needs the whole table (per-sample Fws across all loci).
 */

process FWS_SHARD_SITES {
    tag "${params.fws_shards} shards"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path trusted

    output:
    path 'shard_*.bed', emit: shards

    script:
    // split -n l/N distributes lines into N files without breaking any line, keeping each
    // shard's regions contiguous (sorted) so mpileup -R has good locality. Drop empty shards
    // (when trusted has fewer lines than N) so we don't launch no-op mpileup tasks.
    """
    split -d -a 3 -n l/${params.fws_shards} --additional-suffix=.bed ${trusted} shard_
    find . -maxdepth 1 -name 'shard_*.bed' -empty -delete
    """
}

process FWS_MPILEUP {
    tag "${shard.baseName}"
    label 'process_single'          // bcftools mpileup core is single-threaded
    maxForks params.fws_max_forks   // bound concurrent bam-open storm (NFS-friendly)
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path bams
    path bais
    tuple path(ref), path(fai)
    path shard

    output:
    path "${shard.baseName}.ad.tsv", emit: ad

    script:
    // Column order follows the (sorted) bam list, which is identical for every shard and matches
    // the samples.txt built in FWS_COMPUTE -> AD columns align positionally across shards.
    // --ignore-RG: emit exactly ONE column per BAM (named by file), regardless of @RG SM tags.
    // Without it bcftools groups columns by SM, so a merged/multi-SM BAM yields >1 column and the
    // positional AD<->sample mapping breaks (n_cols != n_samples -> every site dropped in parsing).
    def bam_names = bams.collect { it.name }.join(' ')
    """
    printf '%s\\n' ${bam_names} > bamlist.txt

    bcftools mpileup --ignore-RG -B -q ${params.het_mpileup_q} -Q ${params.het_mpileup_Q} \\
        -d ${params.het_mpileup_max_depth} -a FORMAT/AD -f ${ref} -R ${shard} -b bamlist.txt -Ou \\
      | bcftools norm -m- -f ${ref} -Ou \\
      | bcftools view -e 'ALT="."' -Ou \\
      | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' > ${shard.baseName}.ad.tsv
    """
}

process FWS_COMPUTE {
    tag "${sids.size()} samples"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    val sids
    path ad_tables
    path call_regions

    output:
    path 'fws.tsv', emit: fws

    script:
    // sids and the per-shard bam order match (both derive from the same sorted list), so the AD
    // columns line up. Sort the shard tables by name for a deterministic, reproducible concat.
    def sid_names = sids.join(' ')
    def ad_names = ([ad_tables].flatten()).collect { it.name }.sort().join(' ')
    """
    printf '%s\\n' ${sid_names} > samples.txt
    cat ${ad_names} > ad_table.tsv

    python -m pf_cnv.fws --ad-table ad_table.tsv --samples samples.txt \\
        --min-depth ${params.fws_min_depth} --n-bins ${params.fws_n_bins} \\
        --monoclonal-threshold ${params.fws_monoclonal_threshold} \\
        --exclude-call-regions ${call_regions} --out fws.tsv
    """
}
