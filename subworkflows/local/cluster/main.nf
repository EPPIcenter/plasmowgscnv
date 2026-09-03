include { MAKE_CORE_WINDOWS; MOSDEPTH_WINDOWS; COVERAGE_CLUSTER } from '../../../modules/local/cluster/main.nf'

/*
 * De-novo cohort assignment by coverage-bias clustering. mosdepth per sample over fixed
 * core-genome windows -> normalise -> hierarchical cluster -> cohort_manifest.tsv. Emit the
 * manifest so it can be fed to COVERAGE_GCNV (--cohort_manifest_fnp) on a later run, or used
 * inline once validated.
 */
workflow COVERAGE_CLUSTER_WF {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path

    main:
    ch_windows = MAKE_CORE_WINDOWS(file(regions_class_fnp, checkIfExists: true)).windows
    ch_regions = MOSDEPTH_WINDOWS(ch_bams, ch_windows).regions
    // Known CNV loci are excluded from the clustering windows -- see COVERAGE_CLUSTER's script
    // comment. Both assets, since an add-on region (chr05del/chr07dup) segregates carriers just as
    // hard as a call_regions one.
    ch_excl = Channel.fromPath(
        [params.call_regions_fnp] + (params.extra_regions_fnp ? [params.extra_regions_fnp] : []),
        checkIfExists: true).collect()
    COVERAGE_CLUSTER(ch_regions.collect(), ch_excl)

    emit:
    excluded  = COVERAGE_CLUSTER.out.excluded
    manifest  = COVERAGE_CLUSTER.out.manifest
    profile   = COVERAGE_CLUSTER.out.profile
    // Needed by gCNV BUILD LIBRARY: a published library is only re-usable on NEW samples if the
    // centroids that defined its clusters ship beside the models (CLUSTER_MATCH re-matches
    // against them). When BUILD LIBRARY reuses this clustering it has no LIB_CLUSTER of its own
    // to take them from, so they have to come through here.
    centroids = COVERAGE_CLUSTER.out.centroids
}
