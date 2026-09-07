include {
    BUILD_GCNV_AUX;
    BUILD_NONCORE_EXCLUDE;
    PREPROCESS_INTERVALS;
    ANNOTATE_INTERVALS;
    COLLECT_READ_COUNTS;
    COLLECT_READ_COUNTS as COLLECT_READ_COUNTS_CASE;
    COLLECT_READ_COUNTS as COLLECT_READ_COUNTS_LIBCASE;
    FILTER_INTERVALS;
    DETERMINE_PLOIDY;
    GERMLINE_CNV;
    MODEL_INTERVALS;
    DETERMINE_PLOIDY_CASE;
    GERMLINE_CNV_CASE;
    PUBLISH_GCNV_MODEL;
    PUBLISH_LIBRARY_MODEL;
    PUBLISH_CENTROIDS;
    COLLATE_CALLS;
    POSTPROCESS_CALLS;
    COMBINE_DCR;
} from '../../../modules/local/gcnv/main.nf'

include {
    MAKE_CORE_WINDOWS as LIB_MAKE_CORE_WINDOWS;
    MOSDEPTH_WINDOWS   as LIB_MOSDEPTH;
    COVERAGE_CLUSTER   as LIB_CLUSTER;
    CLUSTER_MATCH;
} from '../../../modules/local/cluster/main.nf'

/*
 * Coverage-based CNV via GATK gCNV. Five modes, selected by params (checked in this order):
 *   CASE          gcnv_model_dir(+ploidy)  -- apply one supplied pre-trained model to all samples.
 *   APPLY LIBRARY gcnv_model_library       -- match each sample to the nearest saved cluster and
 *                                             case-call it against that cluster's model.
 *   BUILD LIBRARY gcnv_build_library        -- de-novo cluster, train one model per cluster (on the
 *                                             training subset -- the neutrals -- that fell into each
 *                                             cluster), publish a library, then case-call every
 *                                             sample against ITS cluster's model (unless train_only).
 *                                             Clusters carrying < gcnv_min_cluster_neutrals neutrals
 *                                             are skipped (warned): too few to train a stable model.
 *   TRAIN         gcnv_training_subset_fnp / gcnv_train_only -- train ONE model on the subset,
 *                                             publish it, then case-call all (unless train_only).
 *   COHORT (default)                         -- train per run-cohort on this run's samples.
 *
 * Every case-calling path (supplied / library / freshly-trained) feeds ONE shared block that keys
 * the model per cohort, so per-cluster and single-model calling reuse the same processes and all
 * modes converge on [cohort, model, calls, ploidy_calls] for COLLATE + POSTPROCESS.
 */
workflow COVERAGE_GCNV {

    take:
    ch_bams          // channel: [ sample_id, bam, bai ]
    call_regions_fnp // path
    genome_fnp       // path (FASTA; .fai and .dict beside it)
    ch_cohort        // channel: [ sample_id, cohort ]
    cohort_is_shared // boolean: ch_cohort came from the pipeline's ONE clustering (an explicit
                     //   --cohort_manifest_fnp, or the manifest --run_cluster produced), rather
                     //   than the 'all' fallback. When true, BUILD LIBRARY reuses it instead of
                     //   clustering again -- see below.
    ch_centroids     // channel: the shared clustering's cluster_centroids.tsv, or empty. Only
                     //   populated when --run_cluster produced the assignment; a SUPPLIED
                     //   --cohort_manifest_fnp carries no centroids, and neither does the 'all'
                     //   fallback. BUILD LIBRARY publishes whichever centroids defined its
                     //   clusters, so this is the shared-clustering counterpart of
                     //   LIB_CLUSTER.out.centroids.

    main:
    def case_supplied = params.gcnv_model_dir as boolean
    def build_library = params.gcnv_build_library as boolean
    def apply_library = (params.gcnv_model_library as boolean) && !build_library && !case_supplied
    def train_only    = params.gcnv_train_only as boolean
    def train_mode    = !case_supplied && !build_library && !apply_library &&
                        (params.gcnv_training_subset_fnp || train_only)
    // Per-sample gCNV status, accumulated from whichever COLLECT_READ_COUNTS branch runs. Every
    // sample writes a row, so gcnv/gcnv_status.tsv answers "was anything skipped?" definitively
    // rather than by the absence of a file.
    def ch_gcnv_status = Channel.empty()
    def do_case       = case_supplied || apply_library || (train_mode && !train_only) ||
                        (build_library && !train_only)

    if (case_supplied && !params.gcnv_ploidy_model_dir) {
        error "gcnv_model_dir is set but gcnv_ploidy_model_dir is not -- CASE mode needs both."
    }

    // Channels feeding the shared case-calling block.
    ch_case_counts     = Channel.empty()   // [ sid, counts ]
    ch_case_cohort     = Channel.empty()   // [ sid, cohort ]  (run cohort, or matched cluster)
    ch_model_by_cohort = Channel.empty()   // [ cohort, gcnv_model, ploidy_model ]
    ch_gcnv            = Channel.empty()    // COHORT result, or empty (train_only / build_library)
    ch_intervals       = Channel.empty()

    if (case_supplied) {
        // --- apply one supplied model ---
        ch_gm = Channel.value(file(params.gcnv_model_dir, checkIfExists: true))
        ch_pm = Channel.value(file(params.gcnv_ploidy_model_dir, checkIfExists: true))
        ch_intervals   = MODEL_INTERVALS(ch_gm).intervals
        ch_crc = COLLECT_READ_COUNTS(ch_bams, ch_intervals)
        ch_case_counts = ch_crc.counts
        ch_gcnv_status = ch_gcnv_status.mix(ch_crc.status)
        ch_case_cohort = ch_cohort
        ch_model_by_cohort = ch_cohort.map { sid, coh -> coh }.unique()
            .combine(ch_gm).combine(ch_pm)                 // [cohort, gcnv_model, ploidy_model]
    }
    else if (apply_library) {
        // --- apply a per-cluster library: match then case-call each sample against its cluster ---
        ch_lib = Channel.fromPath("${params.gcnv_model_library}/*/gcnv-model", type: 'dir', checkIfExists: true)
            .map { g -> tuple(g.parent.name, g, file("${g.parent}/contig-ploidy-model", checkIfExists: true)) }
        ch_model_by_cohort = ch_lib                        // [cluster, gcnv_model, ploidy_model]

        // intervals come from any cluster's model (all clusters share the interval set)
        ch_intervals   = MODEL_INTERVALS(ch_lib.map { cl, g, p -> g }.first()).intervals
        ch_crc = COLLECT_READ_COUNTS(ch_bams, ch_intervals)
        ch_case_counts = ch_crc.counts
        ch_gcnv_status = ch_gcnv_status.mix(ch_crc.status)

        // match: mosdepth over the core clustering windows -> nearest saved centroid
        ch_windows = LIB_MAKE_CORE_WINDOWS(
            Channel.value(file(params.regions_class_fnp, checkIfExists: true))
        ).windows.first()
        ch_regions = LIB_MOSDEPTH(ch_bams, ch_windows).regions
        ch_centroids = Channel.value(file("${params.gcnv_model_library}/cluster_centroids.tsv", checkIfExists: true))
        ch_case_cohort = CLUSTER_MATCH(ch_regions.collect(), ch_centroids).manifest
            .splitCsv(header: true, sep: '\t')
            .map { row -> tuple(row.sample, row.cohort) }
    }
    else {
        // --- build (core-excluded) intervals + count all samples (shared by BUILD/TRAIN/COHORT) ---
        def dict_fnp = genome_fnp.replaceAll(/\.(fa|fasta)$/, '.dict')
        ch_ref = Channel.value(tuple(
            file(genome_fnp, checkIfExists: true),
            file("${genome_fnp}.fai", checkIfExists: true),
            file(dict_fnp, checkIfExists: true),
        ))
        ch_call_regions = Channel.value(file(call_regions_fnp, checkIfExists: true))

        BUILD_GCNV_AUX(ch_call_regions, ch_ref)
        ch_priors = BUILD_GCNV_AUX.out.priors
        ch_ioi = params.gcnv_intervals_of_interest_fnp
            ? Channel.value(file(params.gcnv_intervals_of_interest_fnp, checkIfExists: true))
            : BUILD_GCNV_AUX.out.windows

        ch_exclude = Channel.empty()
        if (params.gcnv_exclude_noncore) {
            ch_exclude = ch_exclude.mix(BUILD_NONCORE_EXCLUDE(
                Channel.value(file(params.regions_class_fnp, checkIfExists: true))).exclude)
        }
        if (params.gcnv_blacklist_intervals_fnp) {
            ch_exclude = ch_exclude.mix(Channel.value(file(params.gcnv_blacklist_intervals_fnp, checkIfExists: true)))
        }
        ch_exclude_list = ch_exclude.collect().ifEmpty([])

        ch_intervals = PREPROCESS_INTERVALS(ch_ref, ch_ioi, ch_exclude_list).intervals
        ch_annotated = ANNOTATE_INTERVALS(ch_ref, ch_intervals).annotated
        ch_crc       = COLLECT_READ_COUNTS(ch_bams, ch_intervals)
        ch_counts    = ch_crc.counts
        ch_gcnv_status = ch_gcnv_status.mix(ch_crc.status)

        // optional training-subset filter (used by TRAIN and BUILD LIBRARY)
        def train_ids = params.gcnv_training_subset_fnp
            ? (file(params.gcnv_training_subset_fnp).readLines()*.trim()
                .findAll { it && !it.startsWith('#') }.collect { it.split(/\s+/)[0] } as Set)
            : null

        if (build_library) {
            // Train one model PER cluster on the (neutral) members that fell into it, and (unless
            // train_only) case-call every sample against ITS cluster's model. The clustering
            // assigns every sample -- neutral and not -- so calling reuses that assignment directly
            // (no centroid re-matching needed, unlike APPLY LIBRARY).
            //
            // ONE CLUSTERING FOR THE WHOLE PIPELINE. This used to always cluster de novo, which
            // meant a run with --run_cluster carried TWO unrelated partitions: covscan and
            // delbreak_cohort built per-group nulls from the published cohort_manifest.tsv while
            // gCNV trained per-library-cluster on its own. Groups that do not correspond make any
            // gCNV-vs-covscan comparison ill-defined and hide which clusters the min-neutrals guard
            // will skip. So when the pipeline already has an authoritative clustering, reuse it;
            // only cluster de novo when there is none.
            if (cohort_is_shared) {
                ch_cluster_of = ch_cohort
                // LIB_CLUSTER is NOT invoked on this branch, so its centroids do not exist --
                // take them from the clustering that actually defined these groups. Empty when
                // the manifest was supplied rather than computed (main.nf warns in that case).
                ch_lib_centroids = ch_centroids
                log.info("gCNV build-library: reusing the pipeline's cluster manifest " +
                         "(covscan/delbreak_cohort use the same groups)")
            } else {
                ch_windows = LIB_MAKE_CORE_WINDOWS(
                    Channel.value(file(params.regions_class_fnp, checkIfExists: true))
                ).windows.first()
                ch_regions = LIB_MOSDEPTH(ch_bams, ch_windows).regions
                LIB_CLUSTER(ch_regions.collect(), Channel.fromPath(
                    [params.call_regions_fnp] +
                    (params.extra_regions_fnp ? [params.extra_regions_fnp] : []),
                    checkIfExists: true).collect())
                ch_lib_centroids = LIB_CLUSTER.out.centroids
                ch_cluster_of = LIB_CLUSTER.out.manifest
                    .splitCsv(header: true, sep: '\t').map { row -> tuple(row.sample, row.cohort) }
                log.info("gCNV build-library: clustering de novo (no --cohort_manifest_fnp and " +
                         "--run_cluster not set); these clusters are gCNV's alone")
            }

            // Per-cluster training counts = the NEUTRAL members of each cluster (train_ids). A
            // cluster's grouped list size therefore == its neutral count, so the min-neutrals guard
            // is just a size filter: clusters with too few neutrals are dropped (warned below) --
            // gCNV needs enough same-bias normals to fit a stable model.
            def min_neu = (params.gcnv_min_cluster_neutrals ?: 10) as int
            ch_train_by_cluster = ch_counts.join(ch_cluster_of)   // [sid, counts, cluster]
                .filter { sid, c, cl -> train_ids == null || train_ids.contains(sid) }
                .map { sid, c, cl -> tuple(cl, c) }.groupTuple()  // [cluster, [neutral counts]]

            // WARN (side-effect) for EVERY undersized cluster -- including ones with zero neutrals,
            // which never reach ch_train_by_cluster -- so the skip is always visible in the log.
            ch_cluster_of
                .map { sid, cl -> tuple(cl, (train_ids == null || train_ids.contains(sid)) ? 1 : 0) }
                .groupTuple().map { cl, flags -> tuple(cl, flags.sum() as int) }
                .filter { cl, n -> n < min_neu }
                .subscribe { cl, n -> log.warn(
                    "gCNV cluster '${cl}': ${n} neutral sample(s) (< gcnv_min_cluster_neutrals=${min_neu}) " +
                    "-- skipping its model and calls; its samples get NO coverage call (other evidence " +
                    "lines still run). Merge clusters: lower --cluster_k or raise --cluster_distance_threshold.") }

            ch_train_valid = ch_train_by_cluster.filter { cl, counts -> counts.size() >= min_neu }

            // FilterIntervals ONCE on all training (neutral) samples -> a common filtered set every
            // cluster model shares (so all samples can be re-counted over one interval set for calling).
            ch_lib_train_all = (train_ids
                    ? ch_counts.filter { sid, c -> train_ids.contains(sid) }
                    : ch_counts)
                .map { sid, c -> tuple('lib', c) }.groupTuple()
            ch_lib_filt = FILTER_INTERVALS(ch_lib_train_all, ch_intervals, ch_annotated).filtered
                .map { c, il -> il }.first()

            ch_lp = DETERMINE_PLOIDY(ch_train_valid.combine(ch_lib_filt), ch_priors).ploidy
            ch_lg = GERMLINE_CNV(
                ch_train_valid.combine(ch_lib_filt)
                    .join(ch_lp.map { cl, m, calls -> tuple(cl, calls) }),
                ch_annotated,
            ).gcnv

            // [cluster, gcnv_model, ploidy_model] -- only the valid (adequately-sized) clusters
            ch_lib_models = ch_lg.map { cl, g, calls, ploidy -> tuple(cl, g) }
                .join(ch_lp.map { cl, m, calls -> tuple(cl, m) })
            PUBLISH_LIBRARY_MODEL(ch_lib_models)
            // Whichever clustering defined the models -- LIB_CLUSTER's own, or the pipeline's
            // shared one. Referencing LIB_CLUSTER.out directly here was a composition error on
            // the shared branch (the process is never invoked): `Access to LIB_CLUSTER.out is
            // undefined`, at workflow-composition time, before any task runs.
            PUBLISH_CENTROIDS(ch_lib_centroids)

            if (!train_only) {
                // re-count ALL samples over the FILTERED intervals (the models' intervals), then feed
                // the shared case block keyed by de-novo cluster. Samples whose cluster was skipped
                // have no model, so the join in the shared block drops them (-> no coverage call).
                ch_crc_lib = COLLECT_READ_COUNTS_LIBCASE(ch_bams, ch_lib_filt)
                ch_case_counts = ch_crc_lib.counts
                ch_gcnv_status = ch_gcnv_status.mix(ch_crc_lib.status)
                ch_case_cohort = ch_cluster_of                    // [sid, cluster] (all samples)
                ch_model_by_cohort = ch_lib_models                // [cluster, gcnv_model, ploidy_model]
            }
            // else train_only: ch_gcnv stays empty -- publish the library, no calls.
        }
        else if (train_mode) {
            // train ONE model on the subset, publish, then (unless train_only) case-call all.
            // FilterIntervals prunes noisy (GC/low-count/extreme) bins -> a cleaner model (matches the
            // standalone bin/gcnv_train_model.sh, which inherited MalariaGEN's filtered intervals).
            // The model's intervals are then the FILTERED subset, so the case pass re-counts over them.
            ch_train_counts = (train_ids
                    ? ch_counts.filter { sid, c -> train_ids.contains(sid) }
                    : ch_counts)
                .map { sid, c -> tuple('train', c) }.groupTuple()
            ch_tr_filt = FILTER_INTERVALS(ch_train_counts, ch_intervals, ch_annotated).filtered  // [train, filtered.il]
            ch_tr_ploidy = DETERMINE_PLOIDY(ch_train_counts.join(ch_tr_filt), ch_priors).ploidy
            ch_tr_gcnv = GERMLINE_CNV(
                ch_train_counts.join(ch_tr_filt)
                    .join(ch_tr_ploidy.map { c, m, calls -> tuple(c, calls) }),
                ch_annotated,
            ).gcnv
            PUBLISH_GCNV_MODEL(
                ch_tr_gcnv.map { c, m, calls, ploidy -> m }.combine(ch_tr_ploidy.map { c, m, calls -> m })
            )
            if (!train_only) {
                ch_tgm = ch_tr_gcnv.map { c, m, calls, ploidy -> m }.first()
                ch_tpm = ch_tr_ploidy.map { c, m, calls -> m }.first()
                // re-count ALL samples over the FILTERED intervals (the model's intervals)
                ch_crc_case = COLLECT_READ_COUNTS_CASE(ch_bams, ch_tr_filt.map { c, il -> il }.first())
                ch_case_counts = ch_crc_case.counts
                ch_gcnv_status = ch_gcnv_status.mix(ch_crc_case.status)
                ch_case_cohort = ch_cohort
                ch_model_by_cohort = ch_cohort.map { sid, coh -> coh }.unique().combine(ch_tgm).combine(ch_tpm)
            }
        }
        else {
            // COHORT (default): FilterIntervals + per run-cohort train + call
            ch_cohort_counts = ch_counts.join(ch_cohort).map { sid, c, coh -> tuple(coh, c) }.groupTuple()
            ch_filtered = FILTER_INTERVALS(ch_cohort_counts, ch_intervals, ch_annotated).filtered
            ch_ploidy = DETERMINE_PLOIDY(ch_cohort_counts.join(ch_filtered), ch_priors).ploidy
            ch_germ_in = ch_cohort_counts.join(ch_filtered).join(ch_ploidy.map { c, m, calls -> tuple(c, calls) })
            ch_gcnv = GERMLINE_CNV(ch_germ_in, ch_annotated).gcnv
        }
    }

    // --- shared case-calling: keys the model per cohort (single model OR per-cluster library) ---
    if (do_case) {
        ch_cc = ch_case_counts.join(ch_case_cohort).map { sid, c, coh -> tuple(coh, c) }.groupTuple()
        ch_ploidy_case = DETERMINE_PLOIDY_CASE(
            ch_cc.join(ch_model_by_cohort.map { coh, g, p -> tuple(coh, p) })
        ).ploidy                                              // [cohort, ploidy_calls]
        ch_case_calls = GERMLINE_CNV_CASE(
            ch_cc.join(ch_ploidy_case).join(ch_model_by_cohort.map { coh, g, p -> tuple(coh, g) })
        ).calls                                               // [cohort, calls]
        ch_gcnv = ch_case_calls.join(ch_ploidy_case)
            .join(ch_model_by_cohort.map { coh, g, p -> tuple(coh, g) })
            .map { cohort, calls, ploidy, model -> tuple(cohort, model, calls, ploidy) }
    }

    // --- shared: collate index map + postprocess per sample (no-op if ch_gcnv empty) ---
    ch_index = COLLATE_CALLS(ch_gcnv).index_map
        .splitCsv(header: true, sep: '\t', elem: 1)
        .map { cohort, row -> tuple(cohort, row.SAMPLE_INDEX, row.SAMPLE_ID) }

    ch_pp = ch_index.combine(ch_gcnv, by: 0)
    POSTPROCESS_CALLS(ch_pp)

    // once every sample is postprocessed, fold the per-sample dCR tables into one tidy long TSV
    COMBINE_DCR(POSTPROCESS_CALLS.out.calls.map { _sid, dcr, _iv, _seg -> dcr }.collect())

    emit:
    gcnv_status = ch_gcnv_status
    calls     = POSTPROCESS_CALLS.out.calls
    combined_dcr = COMBINE_DCR.out.combined
    intervals = ch_intervals
}
