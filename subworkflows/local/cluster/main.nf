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
    ch_windows = MAKE_CORE_WINDOWS(file(regions_class_fnp, checkIfExists: true)).windows.first()
    ch_regions = MOSDEPTH_WINDOWS(ch_bams, ch_windows).regions
    COVERAGE_CLUSTER(ch_regions.collect())

    emit:
    manifest = COVERAGE_CLUSTER.out.manifest
    profile  = COVERAGE_CLUSTER.out.profile
}
