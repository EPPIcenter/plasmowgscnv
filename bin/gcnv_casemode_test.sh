#!/usr/bin/env bash
# Run GATK gCNV in CASE mode against a MalariaGEN pre-trained model, to test whether their
# frozen bias factors (learned on a cohort where CRT dup is globally rare) preserve the CRT
# amplicon that our fresh COHORT-mode training on the CRT-enriched validation set erases.
#
# Why this can work where our cohort-mode run fails: in CASE mode the bias factors, GC curve and
# mean-bias are FIXED from the model; they are not re-fit to this cohort, so a recurrent CNV here
# cannot be absorbed as "bias". MalariaGEN's model was built with gatk 4.5.0.0 (== our container)
# and 500 bp bins over the same 6 drug-resistance contigs, so it drops straight in.
#
# Usage:
#   bin/gcnv_casemode_test.sh <bam_dir> <out_dir> [sWGA|gDNA_MDA] [models_root]
# Defaults: prep=sWGA, models_root=the malariagen-pf8 checkout beside this repo.
# Requires: docker with broadinstitute/gatk:4.5.0.0 (present locally).
set -euo pipefail

BAM_DIR="${1:?need bam_dir}"
OUT="${2:?need out_dir}"
PREP="${3:-sWGA}"
MODELS="${4:-/Users/nhathaway/Documents/source_codes/malariagen-pf8-cnv-calling/assets_pf8/models}"
GATK_IMG="broadinstitute/gatk:4.5.0.0"

PLOIDY_MODEL="${MODELS}/training-${PREP}-contig-ploidy-model"
GCNV_MODEL="${MODELS}/training-${PREP}-gcnv-model"
for d in "$PLOIDY_MODEL" "$GCNV_MODEL"; do [ -d "$d" ] || { echo "missing model: $d" >&2; exit 1; }; done

BAM_DIR="$(cd "$BAM_DIR" && pwd)"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
mkdir -p "$OUT/gcnv"

# Tunables: parallel CollectReadCounts workers, OMP/BLAS threads for the CASE inference, and a
# SHARED counts dir so a preceding train run's counts are reused instead of re-collected.
JOBS="${GCNV_JOBS:-4}"
THREADS="${GCNV_THREADS:-4}"
COUNTS="${GCNV_COUNTS_DIR:-$OUT/counts}"
mkdir -p "$COUNTS"; COUNTS="$(cd "$COUNTS" && pwd)"

# gatk-in-docker helper: mount models (ro), bams (ro), out (rw); run as current uid.
# Running non-root means $HOME (/root) is unwritable, so Theano/matplotlib caches must be
# redirected to a writable path (the gCNV steps are Theano/ADVI). /tmp is world-writable in
# the image; base_compiledir is what our pipeline + MalariaGEN set for the same reason.
MOUNTS=(-v "$MODELS":"$MODELS":ro -v "$BAM_DIR":"$BAM_DIR":ro -v "$OUT":"$OUT")
case "$COUNTS" in "$OUT"|"$OUT"/*) ;; *) MOUNTS+=(-v "$COUNTS":"$COUNTS");; esac
dgatk() { docker run --rm -u "$(id -u):$(id -g)" \
  -e HOME=/tmp -e THEANO_FLAGS="base_compiledir=/tmp/theano,openmp=True" -e MPLCONFIGDIR=/tmp \
  -e OMP_NUM_THREADS="$THREADS" -e MKL_NUM_THREADS="$THREADS" -e OPENBLAS_NUM_THREADS="$THREADS" \
  "${MOUNTS[@]}" -w "$OUT" "$GATK_IMG" gatk "$@"; }

# Count one BAM. GATK CollectReadCounts rejects BAMs whose header carries >1 @RG SM value (merged
# BAMs), so if that's the case we first samtools-reheader to a single SM=sid inside the container
# (header-only rewrite to /tmp, discarded after). args: bam out sid
dcollect() {
  docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp "${MOUNTS[@]}" -w /tmp "$GATK_IMG" bash -c '
    set -e; bam="$1"; il="$2"; out="$3"; sid="$4"; in="$bam"
    # Count unique SM in @RG lines only (a @PG bwa CL record can embed a literal "\tSM:..." that
    # must not be miscounted). Real @RG fields are tab-separated so SM:[^space] stops at the tab.
    nsm=$(samtools view -H "$bam" | grep "^@RG" | grep -oE "SM:[^[:space:]]+" | sort -u | wc -l)
    if [ "$nsm" -gt 1 ]; then
      echo "[reheader] $sid: $nsm @RG SM tags -> SM:$sid"
      samtools view -H "$bam" | sed -E "/^@RG/ s/SM:[^[:space:]]+/SM:$sid/g" | samtools reheader - "$bam" > /tmp/rh.bam
      samtools index /tmp/rh.bam; in=/tmp/rh.bam
    fi
    gatk CollectReadCounts --intervals "$il" --input "$in" --format TSV \
      --interval-merging-rule OVERLAPPING_ONLY --output "$out"
  ' _ "$1" "$IL" "$2" "$3"; }

# 1. Build a Picard interval_list from the model's interval_list.tsv (strip GC_CONTENT; the @SQ
#    header + exact interval order must match the model, so we derive it straight from the model).
IL="$OUT/model_intervals.interval_list"
awk 'BEGIN{FS=OFS="\t"} /^@/{print; next} $1=="CONTIG"{next}
     {print $1,$2,$3,"+","interval_"NR}' "$GCNV_MODEL/interval_list.tsv" > "$IL"
echo "interval_list: $(grep -vc '^@' "$IL") intervals"

# 2. CollectReadCounts per BAM over the model intervals (TSV) -- JOBS at a time, into shared dir.
#    Each parallel job logs to a per-sample .collect.log (not /dev/null) so a failure is diagnosable,
#    and we HARD-CHECK every expected count exists before proceeding -- a missing count silently
#    poisons DetermineGermlineContigPloidy otherwise (a BAM lacking its .bai is the usual culprit).
INPUTS=(); USED=(); launched=0
for bam in "$BAM_DIR"/*.bam; do
  sid="$(basename "$bam" | cut -d. -f1)"
  out="$COUNTS/${sid}.counts.tsv"
  if [ ! -s "$out" ]; then
    echo ">> CollectReadCounts $sid"
    dcollect "$bam" "$out" "$sid" > "$COUNTS/${sid}.collect.log" 2>&1 &
    launched=$((launched+1)); [ $((launched % JOBS)) -eq 0 ] && wait
  fi
  INPUTS+=(--input "$out"); USED+=("$sid")
done
wait
miss=0; for sid in "${USED[@]}"; do
  [ -s "$COUNTS/${sid}.counts.tsv" ] || { echo "  ERROR: counts missing for $sid (see $COUNTS/${sid}.collect.log)" >&2; miss=$((miss+1)); }
done
[ "$miss" -gt 0 ] && { echo "aborting: $miss count file(s) missing -- inspect the .collect.log(s), fix/index or drop the BAM(s), then rerun (cached counts are skipped)" >&2; exit 1; }
echo "collected ${#INPUTS[@]} inputs (/2 samples)"

# 3. DetermineGermlineContigPloidy -- CASE mode (model provides priors + intervals).
if [ ! -d "$OUT/gcnv/case-contig-ploidy-calls" ]; then
  echo ">> DetermineGermlineContigPloidy (CASE)"
  dgatk DetermineGermlineContigPloidy --model "$PLOIDY_MODEL" "${INPUTS[@]}" \
    --output "$OUT/gcnv" --output-prefix case-contig-ploidy \
    --mapping-error-rate 0.01 --sample-psi-scale 0.01
fi

# 4. GermlineCNVCaller -- CASE mode against the frozen model. Model carries bias factors / GC /
#    mean-bias; we pass only inference/calling params (matched to MalariaGEN's config).
if [ ! -d "$OUT/gcnv/case-gcnv-calls" ]; then
  echo ">> GermlineCNVCaller (CASE)"
  # Full inference param set matching MalariaGEN's PredictGermlineCNV (ported 1:1 in our config).
  # Letting the ADVI iteration/convergence params default under-converges the per-sample fit and
  # inflates copy ratios genome-wide (control dCR ~1.5 instead of ~1.0) -- so pass them all.
  dgatk GermlineCNVCaller --run-mode CASE --model "$GCNV_MODEL" \
    --contig-ploidy-calls "$OUT/gcnv/case-contig-ploidy-calls" "${INPUTS[@]}" \
    --output "$OUT/gcnv" --output-prefix case-gcnv \
    --interval-merging-rule OVERLAPPING_ONLY \
    --p-alt 0.00001 --cnv-coherence-length 10000 --max-copy-number 5 --mapping-error-rate 0.01 \
    --sample-psi-scale 1 --depth-correction-tau 10000 \
    --copy-number-posterior-expectation-mode HYBRID --active-class-padding-hybrid-mode 50000 \
    --learning-rate 0.03 --adamax-beta-1 0.9 --adamax-beta-2 0.99 \
    --log-emission-samples-per-round 50 --log-emission-sampling-median-rel-error 0.001 \
    --log-emission-sampling-rounds 20 \
    --max-advi-iter-first-epoch 5000 --max-advi-iter-subsequent-epochs 200 \
    --min-training-epochs 5 --max-training-epochs 50 \
    --initial-temperature 2.0 --num-thermal-advi-iters 2500 \
    --convergence-snr-averaging-window 500 --convergence-snr-trigger-threshold 0.2 \
    --convergence-snr-countdown-window 10 --max-calling-iters 20 \
    --caller-update-convergence-threshold 0.000001 \
    --caller-internal-admixing-rate 0.75 --caller-external-admixing-rate 1.00 \
    --disable-annealing false
fi

# 5. PostprocessGermlineCNVCalls per sample -> dCR + segments/intervals VCFs (haploid ref=1).
i=0
for bam in "$BAM_DIR"/*.bam; do
  sid="$(basename "$bam" | cut -d. -f1)"
  if [ ! -s "$OUT/gcnv/${sid}.segments.vcf.gz" ]; then
    echo ">> Postprocess $sid (index $i)"
    dgatk PostprocessGermlineCNVCalls \
      --calls-shard-path "$OUT/gcnv/case-gcnv-calls" \
      --model-shard-path "$GCNV_MODEL" \
      --contig-ploidy-calls "$OUT/gcnv/case-contig-ploidy-calls" \
      --sample-index "$i" --autosomal-ref-copy-number 1 \
      --output-denoised-copy-ratios "$OUT/gcnv/${sid}.dCR.tsv" \
      --output-genotyped-intervals  "$OUT/gcnv/${sid}.intervals.vcf.gz" \
      --output-genotyped-segments   "$OUT/gcnv/${sid}.segments.vcf.gz"
  fi
  i=$((i+1))
done
echo "DONE -> $OUT/gcnv  (compare CRT amplicon dCR to the cohort-mode runs)"
