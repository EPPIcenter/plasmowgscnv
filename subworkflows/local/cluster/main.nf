include { MAKE_CORE_WINDOWS; MOSDEPTH_WINDOWS; COVERAGE_CLUSTER } from '../../../modules/local/cluster/main.nf'

/*
 * Group samples by their depth across the core genome, and write the groups as cohort_manifest.tsv.
 */
workflow COVERAGE_CLUSTER_WF {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path

    main:
    ch_windows = MAKE_CORE_WINDOWS(file(regions_class_fnp, checkIfExists: true)).windows
    ch_regions = MOSDEPTH_WINDOWS(ch_bams, ch_windows).regions
    // known CNV regions, left out so that carriers do not form a group of their own
    ch_excl = Channel.fromPath(
        [params.call_regions_fnp] + (params.extra_regions_fnp ? [params.extra_regions_fnp] : []),
        checkIfExists: true).collect()
    COVERAGE_CLUSTER(ch_regions.collect(), ch_excl)

    emit:
    excluded  = COVERAGE_CLUSTER.out.excluded
    manifest  = COVERAGE_CLUSTER.out.manifest
    profile   = COVERAGE_CLUSTER.out.profile
    // published with a gCNV library, so that new samples can be matched to its groups
    centroids = COVERAGE_CLUSTER.out.centroids
}
