/*
 * GATK gCNV, with settings that follow MalariaGEN.
 *
 * BUILD_GCNV_AUX -> PREPROCESS_INTERVALS -> ANNOTATE_INTERVALS + COLLECT_READ_COUNTS, then for each group
 * FILTER_INTERVALS -> DETERMINE_PLOIDY -> GERMLINE_CNV -> COLLATE_CALLS -> POSTPROCESS_CALLS.
 */

// Limit threads to task.cpus. Java and the Python processes it starts (Theano, NumPy) otherwise use every
// core of the machine. gatkJavaOpts() limits Java, and these variables limit the numeric libraries.
// conf/base.config also sets a container CPU quota.
def gatkThreadClamp(cpus) {
    [ "export OMP_NUM_THREADS=${cpus} OMP_THREAD_LIMIT=${cpus} OMP_DYNAMIC=FALSE",
      "export MKL_NUM_THREADS=${cpus} MKL_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=${cpus}",
      "export NUMEXPR_NUM_THREADS=${cpus} NUMEXPR_MAX_THREADS=${cpus} VECLIB_MAXIMUM_THREADS=${cpus}",
    ].join('\n    ')
}

// Java heap size and processor count.
def gatkJavaOpts(xmx, cpus) {
    "-Xmx${xmx}m -XX:ActiveProcessorCount=${cpus}"
}

// Heap for the ploidy and caller steps. Python does most of their work, so Java gets a quarter of the
// memory, between 1 and 8 GB, and the rest is left for Python.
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
    // optional, because a BAM that GATK cannot read has no counts; the run continues without that sample
    tuple val(sample_id), path("${sample_id}.counts.tsv"), emit: counts, optional: true
    path "${sample_id}.gcnv_status.tsv", emit: status

    script:
    def xmx = task.memory.toMega().intValue() - 512
    """
    # GATK rejects a BAM with more than one sample name in its @RG lines, as merged BAMs have. Rewrite the
    # header with one name.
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

    # A malformed BAM fails the same way every time, so record it and carry on without the sample. Only
    # parsing errors are handled this way: anything else, including running out of memory, still fails and
    # is retried.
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

    # GATK names its output after the BAM's SM tag, but the rest of the pipeline uses the file name. Set the
    # name here so that the two match later.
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
    # openmp=False, because Theano would otherwise turn it on when OMP_NUM_THREADS is above 1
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
    # The model runs in Python and can use several threads.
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

// Call with an existing model, so that a common CNV in this cohort cannot be learned as normal.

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
    // Reads must be counted over the same intervals the model was trained on, so take them from the model.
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
    // each group is paired with its own model, or all with the same one
    tuple val(cohort), path(counts, stageAs: 'counts/*'), path(ploidy_model)

    output:
    tuple val(cohort), path("${cohort}-case-contig-ploidy-calls"), emit: ploidy

    script:
    def xmx = gatkTheanoXmx(task.memory)
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    """
    mkdir -p tmp
    # openmp=False, because Theano would otherwise turn it on when OMP_NUM_THREADS is above 1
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
    // each group is paired with its own model, or all with the same one
    tuple val(cohort), path(counts, stageAs: 'counts/*'), path(ploidy_calls), path(gcnv_model)

    output:
    tuple val(cohort), path("${cohort}-case-gcnv-calls"), emit: calls

    script:
    def xmx = gatkTheanoXmx(task.memory)
    def input_flags = ([counts].flatten()).collect { "--input ${it}" }.join(' ')
    // the other model settings are stored in the model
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
    // Publish a trained model in the layout that --gcnv_model_dir and --gcnv_ploidy_model_dir expect.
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
    // Publish one group's model in the layout that --gcnv_model_library expects.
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
    // Publish the group profiles that new samples are matched against.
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
    // Python uses most of the memory, so give Java at most 2 GB.
    def xmx = Math.min(task.memory.toMega().intValue().intdiv(2), 2048)
    """
    mkdir -p tmp
    # openmp=False, because Theano would otherwise turn it on when OMP_NUM_THREADS is above 1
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
    // Combine the per-sample copy ratios into one compressed table with a `sample` column.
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
        # GATK positions are 1-based and inclusive. Subtract 1 from the start, so that this table is 0-based
        # and half-open like the pipeline's other outputs.
        awk -v s="\$s" -F'\\t' -v OFS='\\t' '!/^@/ && \$1!="CONTIG" { \$2 = \$2 - 1; print \$0, s }' "\$f" \\
            >> combined_denoised_copy_ratios.tsv
    done
    gzip combined_denoised_copy_ratios.tsv
    """
}
