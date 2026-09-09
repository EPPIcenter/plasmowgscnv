/*
 * GATK gCNV modules (stages 01 + 03), ported from MalariaGEN with numerics preserved 1:1.
 * Per-process software: pf_cnv env for the aux builder, GATK env/container for the rest.
 *
 * Flow: BUILD_GCNV_AUX -> PREPROCESS_INTERVALS -> ANNOTATE_INTERVALS + COLLECT_READ_COUNTS
 *       -> (per cohort) FILTER_INTERVALS -> DETERMINE_PLOIDY -> GERMLINE_CNV (COHORT)
 *       -> COLLATE_CALLS -> POSTPROCESS_CALLS (per sample).
 */

// ------------------------------------------------------------------ thread clamp
// Every GATK step below is a JVM tool, and the gcnvkernel ones additionally fork a Python
// (Theano/numpy) CHILD. Both sides size their thread pools from the processors they can SEE,
// which is the whole machine -- not `task.cpus` -- on a bare/conda run and under `docker`
// without a cpu quota. So each concurrently-scheduled task quietly claimed ~nproc GC/JIT
// threads plus ~nproc BLAS/OpenMP threads, and a full box of tasks drove the load average
// into the hundreds while Nextflow still believed it was inside its cpu pool (the pool only
// accounts for what a task REQUESTS). Clamp both sides to the task's allocation:
//   * -XX:ActiveProcessorCount pins Runtime.availableProcessors(), which is what sizes the
//     GC and JIT thread counts and ForkJoinPool.commonPool -- see gatkJavaOpts().
//   * the env vars below pin whichever BLAS numpy was linked against (MKL in the broad
//     image, OpenBLAS in the conda env) plus numexpr/Accelerate; OMP_THREAD_LIMIT is the
//     hard ceiling no nested parallel region can exceed, and *_DYNAMIC=FALSE stops the
//     runtime re-expanding a team it was told to shrink.
// conf/base.config adds a real cgroup cpu quota on top of this for docker/podman.
def gatkThreadClamp(cpus) {
    [ "export OMP_NUM_THREADS=${cpus} OMP_THREAD_LIMIT=${cpus} OMP_DYNAMIC=FALSE",
      "export MKL_NUM_THREADS=${cpus} MKL_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=${cpus}",
      "export NUMEXPR_NUM_THREADS=${cpus} NUMEXPR_MAX_THREADS=${cpus} VECLIB_MAXIMUM_THREADS=${cpus}",
    ].join('\n    ')
}

// JVM options common to every GATK call: the heap the caller sized, plus the processor pin.
// Measured in the broad image on an 18-core box: unpinned the JVM ergonomically picks G1 with
// ParallelGCThreads=14, ConcGCThreads=4 and CICompilerCount=12 -- ~30 threads per JVM, times
// however many tasks are in flight. Pinned to 6 it is 6/2/3; pinned to 1 the JVM also switches
// G1 -> SerialGC (ParallelGCThreads=0, CICompilerCount=2), which only affects the cpus=1 steps
// (PreprocessIntervals, AnnotateIntervals, and Postprocess -- whose JVM side is a thin wrapper
// around the Python child anyway). cpus=2 keeps G1, so COLLECT_READ_COUNTS/FILTER_INTERVALS are
// unchanged apart from a right-sized GC thread count.
def gatkJavaOpts(xmx, cpus) {
    "-Xmx${xmx}m -XX:ActiveProcessorCount=${cpus}"
}

// Heap for the FOUR steps whose real work is a Theano/Python CHILD, not the JVM:
// DetermineGermlineContigPloidy and GermlineCNVCaller, in both COHORT and CASE form. For these the
// JVM only aggregates the count files and then hands off, so the heap must be a SMALL slice and the
// rest of the task.memory cgroup left to the child -- the same reasoning already applied to
// PostprocessGermlineCNVCalls below.
//
// `mem - 1024` did the opposite: it scaled the heap WITH the cgroup, so a 24 GB container ran a
// 23 GB heap and left 1 GB for the Python that does the actual inference. Measured 2026-09-08 on
// the 24-sample IMMERSE smoke test: GERMLINE_CNV was OOM-killed (exit 137) after aggregating all
// 24 count files, i.e. exactly at the hand-off to Python. Worse, it made every memory-doubling
// RETRY hand even more to the heap and no more to the child, so the retry could not fix it.
//
// A quarter of the container, capped at 8 GB and floored at 1 GB: the JVM side scales with
// samples x intervals (2,200 samples needs more than 24 did) but has no use for tens of GB.
def gatkTheanoXmx(mem) {
    Math.max(Math.min(mem.toMega().intValue().intdiv(4), 8192), 1024)
}

// ------------------------------------------------------------------ stage 01

process BUILD_GCNV_AUX {
    tag 'gcnv_aux'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path call_regions
    tuple path(ref), path(fai), path(dict)

    output:
    path 'gcnv_windows.bed',        emit: windows
    path 'contig_ploidy_priors.tsv', emit: priors

    script:
    """
    python -m pf_cnv.intervals \\
        --call-regions ${call_regions} --fai ${fai} \\
        --flank ${params.gcnv_window_flank} \\
        --out-windows gcnv_windows.bed --out-priors contig_ploidy_priors.tsv \\
        --prior-0 ${params.gcnv_ploidy_prior_0} --prior-1 ${params.gcnv_ploidy_prior_1} \\
        --prior-2 ${params.gcnv_ploidy_prior_2} --prior-3 ${params.gcnv_ploidy_prior_3}
    """
}

process BUILD_NONCORE_EXCLUDE {
    tag 'noncore_exclude'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path regions_class

    output:
    path 'noncore_exclude.bed', emit: exclude

    script:
    def contigs = params.target_contigs.join(',')
    """
    python -m pf_cnv.exclude --regions ${regions_class} --mode exclude \\
        --contigs ${contigs} --out noncore_exclude.bed
    """
}

process PREPROCESS_INTERVALS {
    tag 'preprocess_intervals'
    label 'process_single'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple path(ref), path(fai), path(dict)
    path intervals_of_interest
    path exclude_beds

    output:
    path 'preprocessed.interval_list', emit: intervals

    script:
    def xmx = task.memory.toMega().intValue() - 512
    // Exclusion happens before binning, so no bin straddles an excluded boundary.
    def xl_flags = ([exclude_beds].flatten()).collect { "--exclude-intervals ${it}" }.join(' ')
    """
    gatk PreprocessIntervals --java-options "${gatkJavaOpts(xmx, task.cpus)}" \\
        --reference ${ref} \\
        --intervals ${intervals_of_interest} \\
        ${xl_flags} \\
        --bin-length ${params.gcnv_bin_length} \\
        --padding ${params.gcnv_padding} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output preprocessed.interval_list
    """
}

process ANNOTATE_INTERVALS {
    tag 'annotate_intervals'
    label 'process_single'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple path(ref), path(fai), path(dict)
    path intervals

    output:
    path 'annotated.interval_list', emit: annotated

    script:
    def xmx = task.memory.toMega().intValue() - 512
    """
    gatk AnnotateIntervals --java-options "${gatkJavaOpts(xmx, task.cpus)}" \\
        --reference ${ref} \\
        --intervals ${intervals} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output annotated.interval_list
    """
}

process COLLECT_READ_COUNTS {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple val(sample_id), path(bam), path(bai)
    path intervals

    output:
    // OPTIONAL: a BAM that GATK cannot PARSE yields no counts (see the script). The sample then
    // drops out of the cohort rather than taking the run down; integrate already has a
    // "gCNV never ran for this sample" state, and the marker file below records which and why.
    tuple val(sample_id), path("${sample_id}.counts.tsv"), emit: counts, optional: true
    // EVERY sample writes a status row, success or not -- that is what makes a skip legible. A
    // marker written only on failure cannot distinguish "nothing was skipped" from "the check never
    // ran"; a full table can, and `grep -v ok` answers it in one line.
    path "${sample_id}.gcnv_status.tsv", emit: status

    script:
    def xmx = task.memory.toMega().intValue() - 512
    """
    # GATK CollectReadCounts REJECTS a BAM whose header carries >1 @RG SM value (merged BAMs),
    # before it produces any counts. If this BAM is multi-SM, reheader it to a single SM=sample_id
    # first (header-only rewrite; @RG lines only, so a @PG bwa CL record embedding a literal
    # '\\tSM:...' is not miscounted). Single-SM BAMs pass through untouched.
    printf 'sample\\tgcnv_status\\tnote\\n' > ${sample_id}.gcnv_status.tsv
    in_bam=${bam}
    nsm=\$(samtools view -H ${bam} | grep '^@RG' | grep -oE 'SM:[^[:space:]]+' | sort -u | wc -l)
    if [ "\$nsm" -gt 1 ]; then
        echo "reheader: ${sample_id} has \$nsm @RG SM tags -> collapsing to SM:${sample_id}" >&2
        samtools view -H ${bam} | sed -E '/^@RG/ s/SM:[^[:space:]]+/SM:${sample_id}/g' \\
            | samtools reheader - ${bam} > reheadered.bam
        samtools index reheadered.bam
        in_bam=reheadered.bam
    fi

    # A BAM that cannot be PARSED is a property of that one file and fails identically every time,
    # so the retry ladder only burns attempts before taking the whole cohort down -- measured: one
    # malformed BAM in 2,500 killed a run after 4 identical attempts, with the record's RG tag block
    # missing its null terminator (java.nio.BufferUnderflowException in BinaryTagCodec). Report it
    # as an explicit per-sample skip and continue, the same contract DELLY_CALL uses.
    #
    # NARROW ON PURPOSE. Only htsjdk PARSE failures are treated this way; anything else (OOM, a
    # missing contig, a bad interval list) still exits non-zero so the retry ladder and the run's
    # own error handling see it. An OOM exit code is excluded explicitly -- being killed mid-parse
    # must not be mistaken for a malformed file.
    rc=0
    gatk CollectReadCounts --java-options "${gatkJavaOpts(xmx, task.cpus)}" \\
        --intervals ${intervals} \\
        --input \$in_bam \\
        --format TSV \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output ${sample_id}.counts.tsv 2> crc.err || rc=\$?
    cat crc.err >&2
    if [ "\$rc" -ne 0 ]; then
        if [ "\$rc" -ne 137 ] && [ "\$rc" -ne 247 ] && [ "\$rc" -ne 143 ] \\
           && grep -qE 'BufferUnderflowException|SAMFormatException|Malformed|CRAMException|corrupt' crc.err; then
            rm -f ${sample_id}.counts.tsv
            printf '%s\\tunparseable_bam\\tGATK could not parse this BAM (htsjdk record/tag decode error); no read counts were produced, so the sample is ABSENT from the gCNV line. This is a property of the FILE and is identical on every retry -- the BAM should be investigated, re-aligned or replaced.\\n' \\
                ${sample_id} >> ${sample_id}.gcnv_status.tsv
            echo "WARN ${sample_id}: UNPARSEABLE BAM -- this sample is skipped for gCNV and the run continues WITHOUT it. The input file is malformed and should be investigated; see gcnv/gcnv_status.tsv." >&2
            exit 0
        fi
        exit \$rc
    fi

    # GATK takes the sample name from the BAM's @RG SM tag, which need not equal sample_id
    # (SM may carry plate/well prefixes). That name propagates through the caller into
    # sample_name.txt and thus the POSTPROCESS_CALLS output names, so a mismatch silently
    # splits each sample in two at INTEGRATE -- every other module keys on sample_id. Normalise
    # SM here, on the counts header, so nothing downstream has to know.
    awk -v s='${sample_id}' 'BEGIN{FS=OFS="\\t"} /^@RG/{for(i=1;i<=NF;i++) if(\$i ~ /^SM:/) \$i="SM:" s} {print}' \\
        ${sample_id}.counts.tsv > counts.norm.tsv && mv counts.norm.tsv ${sample_id}.counts.tsv

    printf '%s\\tok\\t\\n' ${sample_id} >> ${sample_id}.gcnv_status.tsv
    """
}

// ------------------------------------------------------------------ stage 03 (per cohort)

process FILTER_INTERVALS {
    tag "${cohort}"
    label 'process_low'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple val(cohort), path(counts, stageAs: 'counts/*')
    path intervals
    path annotated

    output:
    tuple val(cohort), path("${cohort}.filtered.interval_list"), emit: filtered

    script:
    def xmx = task.memory.toMega().intValue() - 512
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    """
    mkdir -p tmp
    gatk FilterIntervals --java-options "${gatkJavaOpts(xmx, task.cpus)}" --tmp-dir tmp \\
        --intervals ${intervals} \\
        --annotated-intervals ${annotated} \\
        ${input_flags} \\
        --minimum-gc-content ${params.filter_intervals_minimum_gc_content} \\
        --maximum-gc-content ${params.filter_intervals_maximum_gc_content} \\
        --minimum-mappability ${params.filter_intervals_minimum_mappability} \\
        --maximum-mappability ${params.filter_intervals_maximum_mappability} \\
        --minimum-segmental-duplication-content ${params.filter_intervals_minimum_segmental_duplication_content} \\
        --maximum-segmental-duplication-content ${params.filter_intervals_maximum_segmental_duplication_content} \\
        --low-count-filter-count-threshold ${params.filter_intervals_low_count_filter_count_threshold} \\
        --low-count-filter-percentage-of-samples ${params.filter_intervals_low_count_filter_percentage_of_samples} \\
        --extreme-count-filter-minimum-percentile ${params.filter_intervals_extreme_count_filter_minimum_percentile} \\
        --extreme-count-filter-maximum-percentile ${params.filter_intervals_extreme_count_filter_maximum_percentile} \\
        --extreme-count-filter-percentage-of-samples ${params.filter_intervals_extreme_count_filter_percentage_of_samples} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output ${cohort}.filtered.interval_list
    """
}

process DETERMINE_PLOIDY {
    tag "${cohort}"
    label 'process_medium'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple val(cohort), path(counts, stageAs: 'counts/*'), path(filtered)
    path priors

    output:
    tuple val(cohort), path("${cohort}-contig-ploidy-model"), path("${cohort}-contig-ploidy-calls"), emit: ploidy

    script:
    def xmx = gatkTheanoXmx(task.memory)
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    """
    mkdir -p tmp
    # NB openmp is pinned OFF: Theano enables it by itself once OMP_NUM_THREADS > 1, and
    # this step ran without it before the clamp -- keep its compile mode (and numerics) as-is.
    ${gatkThreadClamp(task.cpus)}
    THEANO_FLAGS="base_compiledir=tmp,openmp=False" gatk DetermineGermlineContigPloidy --java-options "${gatkJavaOpts(xmx, task.cpus)}" --tmp-dir tmp \\
        ${input_flags} \\
        --intervals ${filtered} \\
        --contig-ploidy-priors ${priors} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output . \\
        --output-prefix ${cohort}-contig-ploidy \\
        --mean-bias-standard-deviation ${params.contig_ploidy_model_mean_bias_standard_deviation} \\
        --mapping-error-rate ${params.contig_ploidy_model_mapping_error_rate} \\
        --global-psi-scale ${params.contig_ploidy_model_global_psi_scale} \\
        --sample-psi-scale ${params.contig_ploidy_model_sample_psi_scale}
    """
}

process GERMLINE_CNV {
    tag "${cohort}"
    label 'process_high'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple val(cohort), path(counts, stageAs: 'counts/*'), path(filtered), path(ploidy_calls)
    path annotated

    output:
    tuple val(cohort), path("${cohort}-gcnv-model"), path("${cohort}-gcnv-calls"), path(ploidy_calls), emit: gcnv

    script:
    def xmx = gatkTheanoXmx(task.memory)
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    """
    mkdir -p tmp
    # gCNV inference is Theano/ADVI (Python), not the JVM. Let its BLAS/OpenMP ops use the
    # cores this task was allocated (process_high). Speedup is modest and workload-dependent
    # -- COHORT mode with many samples / few intervals benefits most; measure before trusting.
    ${gatkThreadClamp(task.cpus)}
    THEANO_FLAGS="base_compiledir=tmp,openmp=True" gatk GermlineCNVCaller --java-options "${gatkJavaOpts(xmx, task.cpus)}" --tmp-dir tmp \\
        --run-mode COHORT \\
        --contig-ploidy-calls ${ploidy_calls} \\
        --intervals ${filtered} \\
        --annotated-intervals ${annotated} \\
        ${input_flags} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output . \\
        --output-prefix ${cohort}-gcnv \\
        --p-alt ${params.gcnv_model_p_alt} \\
        --p-active ${params.gcnv_model_p_active} \\
        --cnv-coherence-length ${params.gcnv_model_cnv_coherence_length} \\
        --class-coherence-length ${params.gcnv_model_class_coherence_length} \\
        --max-copy-number ${params.gcnv_model_max_copy_number} \\
        --max-bias-factors ${params.gcnv_model_max_bias_factors} \\
        --mapping-error-rate ${params.gcnv_model_mapping_error_rate} \\
        --interval-psi-scale ${params.gcnv_model_interval_psi_scale} \\
        --sample-psi-scale ${params.gcnv_model_sample_psi_scale} \\
        --depth-correction-tau ${params.gcnv_model_depth_correction_tau} \\
        --log-mean-bias-standard-deviation ${params.gcnv_model_log_mean_bias_standard_deviation} \\
        --init-ard-rel-unexplained-variance ${params.gcnv_model_init_ard_rel_unexplained_variance} \\
        --num-gc-bins ${params.gcnv_model_num_gc_bins} \\
        --gc-curve-standard-deviation ${params.gcnv_model_gc_curve_standard_deviation} \\
        --copy-number-posterior-expectation-mode ${params.gcnv_model_copy_number_posterior_expectation_mode} \\
        --enable-bias-factors ${params.gcnv_model_enable_bias_factors} \\
        --active-class-padding-hybrid-mode ${params.gcnv_model_active_class_padding_hybrid_mode} \\
        --learning-rate ${params.gcnv_inference_learning_rate} \\
        --adamax-beta-1 ${params.gcnv_inference_adamax_beta_1} \\
        --adamax-beta-2 ${params.gcnv_inference_adamax_beta_2} \\
        --log-emission-samples-per-round ${params.gcnv_inference_log_emission_samples_per_round} \\
        --log-emission-sampling-median-rel-error ${params.gcnv_inference_log_emission_sampling_median_rel_error} \\
        --log-emission-sampling-rounds ${params.gcnv_inference_log_emission_sampling_rounds} \\
        --max-advi-iter-first-epoch ${params.gcnv_inference_max_advi_iter_first_epoch} \\
        --max-advi-iter-subsequent-epochs ${params.gcnv_inference_max_advi_iter_subsequent_epochs} \\
        --min-training-epochs ${params.gcnv_inference_min_training_epochs} \\
        --max-training-epochs ${params.gcnv_inference_max_training_epochs} \\
        --initial-temperature ${params.gcnv_inference_initial_temperature} \\
        --num-thermal-advi-iters ${params.gcnv_inference_num_thermal_advi_iters} \\
        --convergence-snr-averaging-window ${params.gcnv_inference_convergence_snr_averaging_window} \\
        --convergence-snr-trigger-threshold ${params.gcnv_inference_convergence_snr_trigger_threshold} \\
        --convergence-snr-countdown-window ${params.gcnv_inference_convergence_snr_countdown_window} \\
        --max-calling-iters ${params.gcnv_inference_max_calling_iters} \\
        --caller-update-convergence-threshold ${params.gcnv_inference_caller_update_convergence_threshold} \\
        --caller-internal-admixing-rate ${params.gcnv_inference_caller_internal_admixing_rate} \\
        --caller-external-admixing-rate ${params.gcnv_inference_caller_external_admixing_rate} \\
        --disable-annealing ${params.gcnv_inference_disable_annealing}
    """
}

// ------------------------------------------------------------------ stage 03 CASE mode
// Apply a PRE-TRAINED model (a panel-of-normals / MalariaGEN bundle) instead of training on this
// run's samples. Intervals + bias factors + GC curve are frozen in the model, so a recurrent CNV
// in this cohort cannot be re-fit away as "bias" (the failure of COHORT training at large n).

process MODEL_INTERVALS {
    tag 'model_intervals'
    label 'process_single'
    conda params.conda_gatk
    container params.container_gatk

    input:
    path model_dir

    output:
    path 'model.interval_list', emit: intervals

    script:
    // The model's interval_list.tsv IS a GATK annotated-intervals file (@SQ header + CONTIG START
    // END GC_CONTENT). CASE-mode read counts must be collected over exactly these intervals, so we
    // derive the Picard interval_list straight from the model. GATK validates contig compatibility
    // against the BAMs downstream; here we just surface the model's provenance for the run log.
    """
    awk 'BEGIN{FS=OFS="\\t"} /^@/{print;next} \$1=="CONTIG"{next} {print \$1,\$2,\$3,"+","interval_"NR}' \\
        ${model_dir}/interval_list.tsv > model.interval_list
    n=\$(grep -vc '^@' model.interval_list || true)
    ver=\$(cat ${model_dir}/gcnvkernel_version.json 2>/dev/null | tr -d '[:space:]' || echo '?')
    echo "gCNV CASE model=${model_dir} intervals=\$n gcnvkernel=\$ver" >&2
    """
}

process DETERMINE_PLOIDY_CASE {
    tag "${cohort}"
    label 'process_medium'
    conda params.conda_gatk
    container params.container_gatk

    input:
    // model carried in the tuple so it can vary PER COHORT (each cluster its own model); for the
    // single-model paths every cohort is paired with the same model upstream.
    tuple val(cohort), path(counts, stageAs: 'counts/*'), path(ploidy_model)

    output:
    tuple val(cohort), path("${cohort}-case-contig-ploidy-calls"), emit: ploidy

    script:
    def xmx = gatkTheanoXmx(task.memory)
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    """
    mkdir -p tmp
    # NB openmp is pinned OFF: Theano enables it by itself once OMP_NUM_THREADS > 1, and
    # this step ran without it before the clamp -- keep its compile mode (and numerics) as-is.
    ${gatkThreadClamp(task.cpus)}
    THEANO_FLAGS="base_compiledir=tmp,openmp=False" gatk DetermineGermlineContigPloidy --java-options "${gatkJavaOpts(xmx, task.cpus)}" --tmp-dir tmp \\
        --model ${ploidy_model} \\
        ${input_flags} \\
        --output . \\
        --output-prefix ${cohort}-case-contig-ploidy \\
        --mapping-error-rate ${params.contig_ploidy_model_mapping_error_rate} \\
        --sample-psi-scale ${params.contig_ploidy_model_sample_psi_scale}
    """
}

process GERMLINE_CNV_CASE {
    tag "${cohort}"
    label 'process_high'
    conda params.conda_gatk
    container params.container_gatk

    input:
    // model carried in the tuple -> can vary per cohort (per-cluster library); the model dir is
    // joined back to the calls downstream for POSTPROCESS, so it is not re-emitted here.
    tuple val(cohort), path(counts, stageAs: 'counts/*'), path(ploidy_calls), path(gcnv_model)

    output:
    tuple val(cohort), path("${cohort}-case-gcnv-calls"), emit: calls

    script:
    def xmx = gatkTheanoXmx(task.memory)
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    // CASE mode: model-baked params (p-active, bias factors, GC curve, psi/ARD, coherence classes)
    // come from the model; we pass only the calling + ADVI inference params (matched to COHORT).
    """
    mkdir -p tmp
    ${gatkThreadClamp(task.cpus)}
    THEANO_FLAGS="base_compiledir=tmp,openmp=True" gatk GermlineCNVCaller --java-options "${gatkJavaOpts(xmx, task.cpus)}" --tmp-dir tmp \\
        --run-mode CASE \\
        --model ${gcnv_model} \\
        --contig-ploidy-calls ${ploidy_calls} \\
        ${input_flags} \\
        --interval-merging-rule OVERLAPPING_ONLY \\
        --output . \\
        --output-prefix ${cohort}-case-gcnv \\
        --p-alt ${params.gcnv_model_p_alt} \\
        --cnv-coherence-length ${params.gcnv_model_cnv_coherence_length} \\
        --max-copy-number ${params.gcnv_model_max_copy_number} \\
        --mapping-error-rate ${params.gcnv_model_mapping_error_rate} \\
        --sample-psi-scale ${params.gcnv_model_sample_psi_scale} \\
        --depth-correction-tau ${params.gcnv_model_depth_correction_tau} \\
        --copy-number-posterior-expectation-mode ${params.gcnv_model_copy_number_posterior_expectation_mode} \\
        --active-class-padding-hybrid-mode ${params.gcnv_model_active_class_padding_hybrid_mode} \\
        --learning-rate ${params.gcnv_inference_learning_rate} \\
        --adamax-beta-1 ${params.gcnv_inference_adamax_beta_1} \\
        --adamax-beta-2 ${params.gcnv_inference_adamax_beta_2} \\
        --log-emission-samples-per-round ${params.gcnv_inference_log_emission_samples_per_round} \\
        --log-emission-sampling-median-rel-error ${params.gcnv_inference_log_emission_sampling_median_rel_error} \\
        --log-emission-sampling-rounds ${params.gcnv_inference_log_emission_sampling_rounds} \\
        --max-advi-iter-first-epoch ${params.gcnv_inference_max_advi_iter_first_epoch} \\
        --max-advi-iter-subsequent-epochs ${params.gcnv_inference_max_advi_iter_subsequent_epochs} \\
        --min-training-epochs ${params.gcnv_inference_min_training_epochs} \\
        --max-training-epochs ${params.gcnv_inference_max_training_epochs} \\
        --initial-temperature ${params.gcnv_inference_initial_temperature} \\
        --num-thermal-advi-iters ${params.gcnv_inference_num_thermal_advi_iters} \\
        --convergence-snr-averaging-window ${params.gcnv_inference_convergence_snr_averaging_window} \\
        --convergence-snr-trigger-threshold ${params.gcnv_inference_convergence_snr_trigger_threshold} \\
        --convergence-snr-countdown-window ${params.gcnv_inference_convergence_snr_countdown_window} \\
        --max-calling-iters ${params.gcnv_inference_max_calling_iters} \\
        --caller-update-convergence-threshold ${params.gcnv_inference_caller_update_convergence_threshold} \\
        --caller-internal-admixing-rate ${params.gcnv_inference_caller_internal_admixing_rate} \\
        --caller-external-admixing-rate ${params.gcnv_inference_caller_external_admixing_rate} \\
        --disable-annealing ${params.gcnv_inference_disable_annealing}
    """
}

process PUBLISH_GCNV_MODEL {
    // Publish a freshly-trained model bundle (gcnv-model + contig-ploidy-model) as a reusable
    // panel-of-normals, in the layout the CASE path (--gcnv_model_dir / --gcnv_ploidy_model_dir)
    // and bin/gcnv_casemode_test.sh consume. publishDir target is set in conf/modules.config.
    tag 'publish_model'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple path(gcnv_model, stageAs: 'in-gcnv-model'), path(ploidy_model, stageAs: 'in-ploidy-model')

    output:
    tuple path('gcnv-model'), path('contig-ploidy-model'), emit: bundle

    script:
    """
    cp -rL in-gcnv-model gcnv-model
    cp -rL in-ploidy-model contig-ploidy-model
    """
}

process PUBLISH_LIBRARY_MODEL {
    // Publish ONE cluster's trained bundle into the library layout the APPLY path consumes:
    // ${outdir}/gcnv_library/<cluster>/{gcnv-model,contig-ploidy-model}. publishDir in modules.config.
    tag "${cluster}"
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    tuple val(cluster), path(gcnv_model, stageAs: 'in-gcnv-model'), path(ploidy_model, stageAs: 'in-ploidy-model')

    output:
    tuple val(cluster), path('gcnv-model'), path('contig-ploidy-model'), emit: bundle

    script:
    """
    cp -rL in-gcnv-model gcnv-model
    cp -rL in-ploidy-model contig-ploidy-model
    """
}

process PUBLISH_CENTROIDS {
    // Publish the cluster centroids alongside the per-cluster models (${outdir}/gcnv_library/).
    tag 'centroids'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    input:
    path(centroids, stageAs: 'in_centroids.tsv')

    output:
    path 'cluster_centroids.tsv', emit: centroids

    script:
    """
    cp -L in_centroids.tsv cluster_centroids.tsv
    """
}

process COLLATE_CALLS {
    tag "${cohort}"
    label 'process_single'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple val(cohort), path(model), path(calls), path(ploidy_calls)

    output:
    tuple val(cohort), path('sample_index_map.tsv'), emit: index_map

    script:
    """
    echo -e "SAMPLE_INDEX\tSAMPLE_ID" > sample_index_map.tsv
    for d in ${calls}/SAMPLE_*; do
        idx=\$(basename "\$d" | sed 's/SAMPLE_//')
        # sample_name.txt holds the sample id (skip any leading comment lines)
        sid=\$(grep -v '^@' "\$d/sample_name.txt" | head -1)
        echo -e "\${idx}\t\${sid}" >> sample_index_map.tsv
    done
    """
}

process POSTPROCESS_CALLS {
    tag "${sample_id}"
    label 'process_low'
    conda params.conda_gatk
    container params.container_gatk

    input:
    tuple val(cohort), val(sample_index), val(sample_id), path(model), path(calls), path(ploidy_calls)

    output:
    tuple val(sample_id), path("${sample_id}.dCR.tsv"), path("${sample_id}.intervals.vcf.gz"), path("${sample_id}.segments.vcf.gz"), emit: calls

    script:
    // Like the four Theano steps above (see gatkTheanoXmx), PostprocessGermlineCNVCalls' memory
    // pressure is NOT the JVM
    // heap -- it spawns a Python (gcnvkernel/Theano) child to generate segments, and THAT child is
    // the consumer (worse under x86 emulation on Apple Silicon). So the JVM heap must stay SMALL:
    // the rest of the task.memory cgroup is the child's. The old `Xmx = mem - 512` did the opposite
    // -- it scaled the heap WITH the cgroup, so every memory-doubling retry handed almost the whole
    // container to the JVM and starved the child -> repeated silent exit-247 cgroup OOMs at init.
    // Cap the heap at min(half the cgroup, 2 GB); Postprocess's JVM side needs <1 GB on Pf.
    def xmx = Math.min(task.memory.toMega().intValue().intdiv(2), 2048)
    """
    mkdir -p tmp
    # NB openmp is pinned OFF: Theano enables it by itself once OMP_NUM_THREADS > 1, and
    # this step ran without it before the clamp -- keep its compile mode (and numerics) as-is.
    ${gatkThreadClamp(task.cpus)}
    THEANO_FLAGS="base_compiledir=tmp,openmp=False" gatk PostprocessGermlineCNVCalls --java-options "${gatkJavaOpts(xmx, task.cpus)}" --tmp-dir tmp \\
        --calls-shard-path ${calls} \\
        --model-shard-path ${model} \\
        --contig-ploidy-calls ${ploidy_calls} \\
        --sample-index ${sample_index} \\
        --autosomal-ref-copy-number ${params.gcnv_autosomal_ref_copy_number} \\
        --output-denoised-copy-ratios ${sample_id}.dCR.tsv \\
        --output-genotyped-intervals ${sample_id}.intervals.vcf.gz \\
        --output-genotyped-segments ${sample_id}.segments.vcf.gz
    """
}

process COMBINE_DCR {
    // Concatenate every per-sample denoised-copy-ratio table into ONE long-format, tidy TSV: strip
    // the SAM-style @ header lines and the per-file column header, and append a `sample` column.
    // Runs once after all POSTPROCESS_CALLS complete. Output is gzipped (one row per bin per sample).
    tag 'combine_dcr'
    label 'process_single'
    conda params.conda_pf_cnv
    container params.container_pf_cnv

    publishDir "${params.outdir}/gcnv", mode: params.publish_dir_mode

    input:
    path dcrs, stageAs: 'dcr/*'

    output:
    path 'combined_denoised_copy_ratios.tsv.gz', emit: combined

    script:
    """
    printf 'CONTIG\\tSTART\\tEND\\tLINEAR_COPY_RATIO\\tsample\\n' > combined_denoised_copy_ratios.tsv
    for f in dcr/*.dCR.tsv; do
        s=\$(basename "\$f" .dCR.tsv)
        # GATK writes START/END 1-based INCLUSIVE. This published TSV is one of OUR reports, and
        # every coordinate the pipeline reports is 0-based half-open, so the bins line up with the
        # covscan track / het blocks / block BEDs without anyone converting by hand. Only the START
        # moves (1-based inclusive [s,e] == 0-based half-open [s-1,e)); END is already correct.
        # The re-cut is recorded in assets/results_README.md, and bin/backfill_from_results.py
        # converts BACK when it regenerates per-sample .dCR.tsv files in GATK's own space.
        awk -v s="\$s" -F'\\t' -v OFS='\\t' '!/^@/ && \$1!="CONTIG" { \$2 = \$2 - 1; print \$0, s }' "\$f" \\
            >> combined_denoised_copy_ratios.tsv
    done
    gzip combined_denoised_copy_ratios.tsv
    """
}
