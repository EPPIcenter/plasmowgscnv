/*
 * Fws, split into pieces that run in parallel.
 *
 * bcftools mpileup is single-threaded, so FWS_SHARD_SITES splits the trusted sites by region. For small
 * cohorts, FWS_MPILEUP reads every BAM for each piece and the tables are concatenated. Otherwise
 * FWS_MPILEUP_TILE also splits the BAMs into groups, to limit open files, and FWS_MERGE_TILES joins them.
 * FWS_COMPUTE then calculates Fws from the whole table. Both routes give the same result.
 */

process FWS_SHARD_SITES {
    tag "${params.fws_region_batch.toInteger() > 0 ? params.fws_region_batch + ' sites/shard' : params.fws_shards + ' shards'}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path trusted

    output:
    path 'shard_*.bed', emit: shards

    script:
    // At most fws_region_batch sites per piece, or a fixed number of pieces if that is 0. Empty pieces are
    // removed.
    def batch = params.fws_region_batch.toInteger()
    def spec  = batch > 0 ? "-l ${batch}" : "-n l/${params.fws_shards}"
    """
    split -d -a 5 ${spec} --additional-suffix=.bed ${trusted} shard_
    find . -maxdepth 1 -name 'shard_*.bed' -empty -delete
    """
}

process FWS_MPILEUP {
    tag "${shard.baseName}"
    label 'process_single'
    maxForks params.fws_max_forks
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
    // Columns follow the sorted BAM list, which is the same for every piece. --ignore-RG gives one column
    // per BAM; otherwise a BAM with several sample names gets several, and columns no longer match samples.
    //
    // mpileup adds a placeholder allele, <*>, at every site. Only real alternate alleles are needed here.
    def bam_names = bams.collect { it.name }.join(' ')
    """
    printf '%s\\n' ${bam_names} > bamlist.txt

    bcftools mpileup --ignore-RG -B -q ${params.het_mpileup_q} -Q ${params.het_mpileup_Q} \\
        -d ${params.het_mpileup_max_depth} -a FORMAT/AD -f ${ref} -R ${shard} -b bamlist.txt -Ou \\
      | bcftools norm -m- -f ${ref} -Ou \\
      | bcftools view -e 'ALT="." || ALT="<*>"' -Ou \\
      | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' > ${shard.baseName}.ad.tsv
    """
}

process FWS_MPILEUP_TILE {
    // One mpileup per region piece and BAM group, which limits how many files are open at once. Groups can
    // find different alleles, so the tables are joined rather than concatenated.
    tag "${shard.baseName}/g${gid}"
    label 'process_single'
    maxForks params.fws_max_forks
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(gid), val(sids), path(bams), path(bais)
    tuple path(ref), path(fai)
    // `each path(...)`, not `each`: without path() the file is not staged, and a container cannot see it.
    each path(shard)

    output:
    path "${shard.baseName}.g${gid}.ad.tsv", emit: tile

    script:
    // Keeps the <*> rows: their reference depth fills in samples whose group did not find an allele. The
    // `#samples` header tells the merge which column is which sample.
    def bam_names = bams.collect { it.name }.join(' ')
    def sid_hdr   = sids.join(' ')
    def out       = "${shard.baseName}.g${gid}.ad.tsv"
    """
    printf '%s\\n' ${bam_names} > bamlist.txt
    printf '#samples' > ${out}; printf '\\t%s' ${sid_hdr} >> ${out}; printf '\\n' >> ${out}

    bcftools mpileup --ignore-RG -B -q ${params.het_mpileup_q} -Q ${params.het_mpileup_Q} \\
        -d ${params.het_mpileup_max_depth} -a FORMAT/AD -f ${ref} -R ${shard} -b bamlist.txt -Ou \\
      | bcftools norm -m- -f ${ref} -Ou \\
      | bcftools view -e 'ALT="."' -Ou \\
      | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%AD]\\n' >> ${out}
    """
}

process FWS_MERGE_TILES {
    // Join the pieces into one table, identical to a single joint mpileup (see src/pf_cnv/fws_merge.py).
    tag "${sids.size()} samples"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    val sids
    path tiles

    output:
    path 'ad_table.tsv', emit: ad

    script:
    def sid_names  = sids.join(' ')
    def tile_names = ([tiles].flatten()).collect { it.name }.join(' ')
    """
    printf '%s\\n' ${sid_names} > samples.txt
    python -m pf_cnv.fws_merge --samples samples.txt --out ad_table.tsv ${tile_names}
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
    path meta                       // sample -> population group, or a placeholder file

    output:
    path 'fws.tsv', emit: fws
    path 'fws_status.tsv', emit: status, optional: true      // both only with --fws_meta_fnp
    path 'by_group/*.fws.tsv', emit: by_group, optional: true

    script:
    // One table is used directly; several are concatenated first, under a name that no input can have.
    def sid_names = sids.join(' ')
    def ad_list   = ([ad_tables].flatten()).collect { it.name }.sort()
    def ad_in     = ad_list.size() == 1 ? ad_list[0] : 'fws_input_ad.tsv'
    def concat    = ad_list.size() == 1 ? '' : "cat ${ad_list.join(' ')} > ${ad_in}\n"
    // Population groups are applied here, so changing them does not repeat the mpileup.
    def meta_args = meta.name == 'NO_FWS_META.txt' ? '' :
        "--meta '${meta}' --group-col '${params.fws_group_col}' --sample-col '${params.fws_sample_col}'" +
        " --min-group-size ${params.fws_min_group_size} --status-out fws_status.tsv --by-group-dir by_group"
    """
    printf '%s\\n' ${sid_names} > samples.txt
    ${concat}python -m pf_cnv.fws --ad-table ${ad_in} --samples samples.txt \\
        --min-depth ${params.fws_min_depth} --n-bins ${params.fws_n_bins} \\
        --monoclonal-threshold ${params.fws_monoclonal_threshold} \\
        --exclude-call-regions ${call_regions} ${meta_args} --out fws.tsv
    """
}
