include {
    BUILD_GCNV_AUX;
    BUILD_NONCORE_EXCLUDE;
    PREPROCESS_INTERVALS;
    ANNOTATE_INTERVALS;
    COLLECT_READ_COUNTS;
    FILTER_INTERVALS;
    DETERMINE_PLOIDY;
    GERMLINE_CNV;
    COLLATE_CALLS;
    POSTPROCESS_CALLS;
} from '../../../modules/local/gcnv/main.nf'

/*
 * Coverage-based CNV via GATK gCNV (stages 01 + 03), trained PER COHORT.
 *
 * Intervals + read counts are shared; FilterIntervals + ploidy + GermlineCNVCaller (COHORT)
 * + postprocess run once per cohort from the required cohort manifest (sample<TAB>cohort).
 * Only same-bias samples are modelled together (MalariaGEN's CLUSTER concept).
 */
workflow COVERAGE_GCNV {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    call_regions_fnp // path
    genome_fnp       // path (FASTA; .fai and .dict beside it)
    ch_cohort        // channel: [ sample_id, cohort ]  (built in main.nf; default single cohort)

    main:
    def dict_fnp = genome_fnp.replaceAll(/\.(fa|fasta)$/, '.dict')
    ch_ref = Channel.value(tuple(
        file(genome_fnp, checkIfExists: true),
        file("${genome_fnp}.fai", checkIfExists: true),
        file(dict_fnp, checkIfExists: true),
    ))
    ch_call_regions = Channel.value(file(call_regions_fnp, checkIfExists: true))

    // --- stage 01: aux files + intervals + read counts (shared across cohorts) ---
    BUILD_GCNV_AUX(ch_call_regions, ch_ref)
    ch_priors = BUILD_GCNV_AUX.out.priors.first()

    ch_ioi = params.gcnv_intervals_of_interest_fnp
        ? Channel.value(file(params.gcnv_intervals_of_interest_fnp, checkIfExists: true))
        : BUILD_GCNV_AUX.out.windows.first()

    // --- intervals to exclude before binning ---
    // Non-Core (subtelomeric / centromeric / hypervariable) bins are recurrent collapsed-paralog
    // artifacts: they fragment every contig into far more segments than genotype.py's guard
    // allows, and they perturb the cohort bias model enough to erase real calls. Excluding them
    // keeps training on well-behaved sequence. hrp2/hrp3 sit inside Core under the 2026_07
    // boundaries, so this does not cost the deletion loci.
    ch_exclude = Channel.empty()
    if (params.gcnv_exclude_noncore) {
        ch_exclude = ch_exclude.mix(
            BUILD_NONCORE_EXCLUDE(
                Channel.value(file(params.regions_class_fnp, checkIfExists: true))
            ).exclude
        )
    }
    if (params.gcnv_blacklist_intervals_fnp) {
        ch_exclude = ch_exclude.mix(
            Channel.value(file(params.gcnv_blacklist_intervals_fnp, checkIfExists: true))
        )
    }
    ch_exclude_list = ch_exclude.collect().ifEmpty([])

    ch_intervals = PREPROCESS_INTERVALS(ch_ref, ch_ioi, ch_exclude_list).intervals.first()
    ch_annotated = ANNOTATE_INTERVALS(ch_ref, ch_intervals).annotated.first()
    ch_counts    = COLLECT_READ_COUNTS(ch_bams, ch_intervals).counts  // [ sid, counts ]

    // --- assign each sample's read counts to its cohort (ch_cohort provided by main.nf) ---
    ch_cohort_counts = ch_counts
        .join(ch_cohort)                         // [ sid, counts, cohort ]
        .map { sid, counts, cohort -> tuple(cohort, counts) }
        .groupTuple()                            // [ cohort, [counts...] ]

    // --- stage 03 (per cohort) ---
    ch_filtered = FILTER_INTERVALS(ch_cohort_counts, ch_intervals, ch_annotated).filtered

    ch_ploidy = DETERMINE_PLOIDY(
        ch_cohort_counts.join(ch_filtered),      // [ cohort, counts, filtered ]
        ch_priors,
    ).ploidy                                     // [ cohort, ploidy_model, ploidy_calls ]

    ch_germ_in = ch_cohort_counts
        .join(ch_filtered)                       // [ cohort, counts, filtered ]
        .join(ch_ploidy.map { c, model, calls -> tuple(c, calls) })  // + ploidy_calls
    ch_gcnv = GERMLINE_CNV(ch_germ_in, ch_annotated).gcnv  // [ cohort, model, calls, ploidy_calls ]

    // --- postprocess per sample (map sample index -> id from the calls dir) ---
    ch_index = COLLATE_CALLS(ch_gcnv).index_map
        .splitCsv(header: true, sep: '\t', elem: 1)
        .map { cohort, row -> tuple(cohort, row.SAMPLE_INDEX, row.SAMPLE_ID) }

    ch_pp = ch_index.combine(ch_gcnv, by: 0)     // [ cohort, index, sid, model, calls, ploidy ]
    POSTPROCESS_CALLS(ch_pp)

    emit:
    calls     = POSTPROCESS_CALLS.out.calls      // [ sid, dCR, intervals.vcf.gz, segments.vcf.gz ]
    intervals = ch_intervals
}
