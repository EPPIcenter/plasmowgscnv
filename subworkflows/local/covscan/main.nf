include { COVSCAN_WINDOWS; COVSCAN_MOSDEPTH; COVSCAN } from '../../../modules/local/covscan/main.nf'

/*
 * Read-depth scan without a trained model: depth in small windows, compared with the samples of the same
 * group, giving segments, one row per sample and gene, and sample quality.
 */
workflow COVSCAN_WF {

    take:
    ch_bams           // channel: [ sample_id, bam, bai ]
    regions_class_fnp // path
    control_bed       // path
    call_regions      // path
    extra_regions     // path -- assets/extra_regions.onebased.tsv (NO_EXTRA_REGIONS.txt to skip)
    footprints        // path -- breakpoints_tandem.onebased.tsv; required
    neutral_samples   // path -- known CNV-negatives for the null (NO_NEUTRALS.txt to skip)
    paralogs          // path -- paralog_genes.bed (NO_PARALOGS.txt to skip)
    artifact_blacklist // path -- known-artifact loci (NO_BLACKLIST.txt to skip)
    cohort_manifest   // path (NO_MANIFEST.txt when not supplied)
    genome_fnp        // path or null -- reference FASTA for GC correction

    main:
    ch_windows = COVSCAN_WINDOWS(file(regions_class_fnp, checkIfExists: true)).windows
    ch_regions = COVSCAN_MOSDEPTH(ch_bams, ch_windows).regions
    // GC correction is skipped without a reference
    ch_ref = genome_fnp
        ? Channel.value([file(genome_fnp, checkIfExists: true),
                         file("${genome_fnp}.fai", checkIfExists: true)])
        : Channel.value([file("${projectDir}/etc/NO_GENOME.txt"),
                         file("${projectDir}/etc/NO_GENOME.txt.fai")])
    COVSCAN(ch_regions.collect(), control_bed, call_regions, extra_regions, footprints,
            neutral_samples, paralogs,
            artifact_blacklist,
            cohort_manifest, ch_ref)

    emit:
    segments = COVSCAN.out.segments
    regions  = ch_regions
    blocks   = COVSCAN.out.blocks
    discovery_blocks = COVSCAN.out.discovery_blocks
    loci     = COVSCAN.out.loci
    samples  = COVSCAN.out.samples
    covclass = COVSCAN.out.covclass
    discovered = COVSCAN.out.discovered
    discovered_carriers = COVSCAN.out.discovered_carriers
    track      = COVSCAN.out.track
}
