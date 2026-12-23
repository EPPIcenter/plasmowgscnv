/*
 * Fws within-host diversity, sharded by genomic region.
 *
 * The joint mpileup over the whole cohort is the bottleneck and bcftools mpileup's core is
 * single-threaded (--threads only helps BGZF I/O, and we pipe -Ou), so region sharding -- not
 * threads -- is the way to parallelise. FWS_SHARD_SITES splits the trusted-sites BED into
 * contiguous chunks (by size, fws_region_batch, or a fixed fws_shards count); FWS_MPILEUP runs the
 * mpileup->norm->view->query pipeline per chunk in parallel (identical bam column order across every
 * shard, so the partial AD tables just concatenate); FWS_COMPUTE concatenates them and runs the
 * single pf_cnv.fws reduction, which needs the whole table (per-sample Fws across all loci).
 *
 * For large cohorts, FWS_MPILEUP_TILE + FWS_MERGE_TILES additionally split the bam list into groups
 * (by size, fws_bam_batch, or a fixed fws_bam_shards count) to cap open file handles; see below.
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
    // Two ways to size the region shards; both keep each shard's regions contiguous (sorted) so
    // mpileup -R has good locality, and both drop empty shards so we don't launch no-op tasks.
    //   fws_region_batch > 0 (preferred): `split -l B` -> shards of <= B sites each, so the shard
    //     COUNT scales with panel size (ceil(n_sites/B)).
    //   else: `split -n l/N` -> exactly N shards regardless of size.
    // -a 5 leaves room for the many shards a size cap can produce on a large panel.
    def batch = params.fws_region_batch.toInteger()
    def spec  = batch > 0 ? "-l ${batch}" : "-n l/${params.fws_shards}"
    """
    split -d -a 5 ${spec} --additional-suffix=.bed ${trusted} shard_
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
    // mpileup always appends the <*> "non-ref" symbolic allele (it's what bcftools call needs;
    // unused here since we only export AD). norm -m- splits it into its own biallelic row, so every
    // variant would otherwise be written twice (real ALT + <*>) and every monomorphic site as a lone
    // <*> row. Drop <*> (and the never-emitted literal ".") so only real biallelic ALT rows hit the
    // AD table -- a size/IO win only: pf_cnv.parse_ad_table already skips <*>/non-SNP rows, so the
    // parsed input (and every Fws value) is byte-for-byte unchanged.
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
    // Large-cohort variant of FWS_MPILEUP (engaged when fws_bam_batch > 0 or fws_bam_shards > 1). One
    // mpileup per (region shard x bam GROUP) instead of per shard over all bams, so peak open handles
    // drop to ~group_size*n_shards -- the fix for cohorts where n_shards*n_bams storms the filer even
    // at fws_max_forks=1. The tiles are outer-joined by FWS_MERGE_TILES (a group only discovers ALTs
    // from its own bams, so they no longer share a column shape and can't just concatenate).
    tag "${shard.baseName}/g${gid}"
    label 'process_single'          // bcftools mpileup core is single-threaded
    maxForks params.fws_max_forks   // still cap concurrent tiles (belt-and-suspenders vs the storm)
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(gid), val(sids), path(bams), path(bais)
    tuple path(ref), path(fai)
    // `each path(shard)` -- NOT a bare `each shard`. The bare form treats the item as a VALUE, so
    // ${shard} renders the producing task's absolute host path; under Docker that path is not
    // mounted in this task's container and mpileup dies with "Could not parse the regions"
    // (exit 255). The path() qualifier stages the file, so it is referenced by basename.
    each path(shard)

    output:
    path "${shard.baseName}.g${gid}.ad.tsv", emit: tile

    script:
    // Unlike FWS_MPILEUP we KEEP the <*> non-ref rows (filter is the no-op ALT="." only): the merge
    // reads their per-sample ref depth to fill samples whose group didn't discover a given ALT. The
    // '#samples' header names this tile's columns (== the group's bam order) so the merge can map them
    // onto the global sample order with no side-channel manifest. printf builds the header without
    // embedding literal tabs in the Groovy string ('\\t%s' is reused once per sample id).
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
    // Outer-join the per-(shard x group) tiles into ONE cohort AD table (columns in samples.txt
    // order), faithful cell-for-cell to the un-split joint mpileup -> Fws unchanged. See
    // src/pf_cnv/fws_merge.py for the join semantics and tests/test_fws_merge.py for the proof.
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
    path meta                       // sample -> population group, or the NO_FWS_META.txt sentinel

    output:
    path 'fws.tsv', emit: fws
    path 'fws_status.tsv', emit: status, optional: true      // both only with --fws_meta_fnp
    path 'by_group/*.fws.tsv', emit: by_group, optional: true

    script:
    // sids and the per-shard bam order match (both derive from the same sorted list), so the AD
    // columns line up. FWS_COMPUTE runs pf_cnv.fws over exactly ONE AD table, and gets its input(s)
    // differently per mode:
    //   - split mode: FWS_MERGE_TILES already emitted the single merged table (staged here as
    //     ad_table.tsv) -> feed it straight to pf_cnv.fws, NO concat. (The old unconditional
    //     `cat ad_table.tsv > ad_table.tsv` was both a redundant self-copy and, under
    //     process.shell's noclobber -C, a fatal self-overwrite -- that was the bug.)
    //   - classic mode: several per-shard tables (shard_*.ad.tsv) -> concatenate them (sorted for a
    //     deterministic order) into a distinct name that can never collide with a staged input.
    // Inputs are bound before the script is evaluated, so ad_list.size() is the real table count.
    def sid_names = sids.join(' ')
    def ad_list   = ([ad_tables].flatten()).collect { it.name }.sort()
    def ad_in     = ad_list.size() == 1 ? ad_list[0] : 'fws_input_ad.tsv'
    def concat    = ad_list.size() == 1 ? '' : "cat ${ad_list.join(' ')} > ${ad_in}\n"
    // Grouping happens HERE, not in the mpileup: the AD table is the same whoever is compared with
    // whom, so adding or changing the metadata does not re-run the mpileup under -resume.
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
