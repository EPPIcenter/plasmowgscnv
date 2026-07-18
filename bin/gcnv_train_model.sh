#!/usr/bin/env bash
# Train a gCNV COHORT-mode model on a NEUTRAL (CNV-negative) sample set, then save it as a
# reusable bundle that bin/gcnv_casemode_test.sh can call in CASE mode -- a panel-of-normals.
#
# Why: cohort-mode training on the full CRT-enriched cohort lets the bias factors absorb the
# recurrent amplicon (dCR ~1.9 -> ~1.1, dups erased). Training on ONLY neutral samples means no
# amplicon covariance exists in the training set, so no amplicon factor is learned; freezing that
# model and applying it in CASE mode preserves real dups in the full cohort. Unlike MalariaGEN's
# global model, this is trained on YOUR sWGA coverage, so the bias correction matches your data.
#
# Interval definition, GC annotation and ploidy priors are borrowed from a TEMPLATE model (default:
# MalariaGEN sWGA), which (a) needs no reference FASTA and (b) makes this a controlled head-to-head
# vs the MalariaGEN model: identical intervals, only the training samples differ.
#
# Usage:
#   bin/gcnv_train_model.sh <bam_dir> <out_dir> <neutral_sample_list> [model_name] [template_root] [template_prep]
#     neutral_sample_list : file, one sample-id per line (the CNV-negative training samples)
#     model_name          : label for the bundle (default: neutral)
# Output: <out_dir>/training-<model_name>-{gcnv,contig-ploidy}-model  (+ -calls, + training_info.txt)
# Then:   bin/gcnv_casemode_test.sh <all_bams> <case_out> <model_name> <out_dir>
# Requires: docker broadinstitute/gatk:4.5.0.0.
set -euo pipefail

BAM_DIR="${1:?need bam_dir}"
OUT="${2:?need out_dir}"
NEUTRAL_LIST="${3:?need neutral_sample_list file}"
NAME="${4:-neutral}"
TMPL_ROOT="${5:-/Users/nhathaway/Documents/source_codes/malariagen-pf8-cnv-calling/assets_pf8/models}"
TMPL_PREP="${6:-sWGA}"
GATK_IMG="broadinstitute/gatk:4.5.0.0"

TMPL_GCNV="${TMPL_ROOT}/training-${TMPL_PREP}-gcnv-model"
TMPL_PLOIDY="${TMPL_ROOT}/training-${TMPL_PREP}-contig-ploidy-model"
ANNOTATED="${TMPL_GCNV}/interval_list.tsv"          # CONTIG START END GC_CONTENT (== annotated-intervals)
PRIORS="${TMPL_PLOIDY}/contig_ploidy_prior.tsv"
for f in "$ANNOTATED" "$PRIORS"; do [ -f "$f" ] || { echo "missing template: $f" >&2; exit 1; }; done
[ -f "$NEUTRAL_LIST" ] || { echo "missing neutral list: $NEUTRAL_LIST" >&2; exit 1; }

BAM_DIR="$(cd "$BAM_DIR" && pwd)"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"

# Tunables: parallel CollectReadCounts workers, OMP/BLAS threads for the ADVI inference (COHORT
# training with many samples / few intervals benefits most -- our exact case), and a SHARED counts
# dir so the later case-call reuses these counts instead of re-collecting them.
JOBS="${GCNV_JOBS:-4}"
THREADS="${GCNV_THREADS:-4}"
COUNTS="${GCNV_COUNTS_DIR:-$OUT/counts}"
mkdir -p "$COUNTS"; COUNTS="$(cd "$COUNTS" && pwd)"

# Mount COUNTS only if it lives outside OUT (else it is already covered, and a nested bind is noise).
MOUNTS=(-v "$TMPL_ROOT":"$TMPL_ROOT":ro -v "$BAM_DIR":"$BAM_DIR":ro -v "$OUT":"$OUT")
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

# neutral sample id set (token before first dot; ignores blank/# lines)
mapfile -t NEUTRAL < <(grep -vE '^\s*(#|$)' "$NEUTRAL_LIST" | awk '{print $1}' | cut -d. -f1 | sort -u)
echo "neutral training samples requested: ${#NEUTRAL[@]}"

# Picard interval_list (strip GC) from the template, for CollectReadCounts + --intervals.
IL="$OUT/model_intervals.interval_list"
awk 'BEGIN{FS=OFS="\t"} /^@/{print;next} $1=="CONTIG"{next} {print $1,$2,$3,"+","interval_"NR}' "$ANNOTATED" > "$IL"

# 1. CollectReadCounts for the neutral samples only -- run JOBS at a time (JVM step, no Theano).
INPUTS=(); USED=(); launched=0
for sid in "${NEUTRAL[@]}"; do
  bam=$(ls "$BAM_DIR/${sid}"*.bam 2>/dev/null | head -1 || true)
  [ -z "$bam" ] && { echo "  WARN: no bam for $sid, skipping" >&2; continue; }
  out="$COUNTS/${sid}.counts.tsv"
  if [ ! -s "$out" ]; then
    echo ">> CollectReadCounts $sid"
    dcollect "$bam" "$out" "$sid" > "$COUNTS/${sid}.collect.log" 2>&1 &
    launched=$((launched+1)); [ $((launched % JOBS)) -eq 0 ] && wait
  fi
  INPUTS+=(--input "$out"); USED+=("$sid")
done
wait
miss=0; for sid in "${USED[@]}"; do [ -s "$COUNTS/${sid}.counts.tsv" ] || { echo "  ERROR: counts missing for $sid (see $COUNTS/${sid}.collect.log)" >&2; miss=$((miss+1)); }; done
[ "$miss" -gt 0 ] && { echo "aborting: $miss count file(s) missing -- inspect the .collect.log(s), fix/index or drop the BAM(s), then rerun" >&2; exit 1; }
echo "training on ${#USED[@]} samples over $(grep -vc '^@' "$IL") intervals"

# 2. DetermineGermlineContigPloidy -- COHORT (train). Produces the ploidy MODEL + calls.
PLOIDY_OUT="$OUT/training-${NAME}-contig-ploidy"
if [ ! -d "${PLOIDY_OUT}-model" ]; then
  echo ">> DetermineGermlineContigPloidy (COHORT/train)"
  dgatk DetermineGermlineContigPloidy "${INPUTS[@]}" \
    --contig-ploidy-priors "$PRIORS" --intervals "$IL" \
    --interval-merging-rule OVERLAPPING_ONLY \
    --output "$OUT" --output-prefix "training-${NAME}-contig-ploidy" \
    --mean-bias-standard-deviation 0.1 --mapping-error-rate 0.01 \
    --global-psi-scale 0.001 --sample-psi-scale 0.01
fi

# 3. GermlineCNVCaller -- COHORT (train). Produces the gCNV MODEL (frozen bias factors) + calls.
#    Full model + inference param set, ported 1:1 from MalariaGEN / our pf_cnv.config.
GCNV_OUT="$OUT/training-${NAME}-gcnv"
if [ ! -d "${GCNV_OUT}-model" ]; then
  echo ">> GermlineCNVCaller (COHORT/train) -- this is the slow step"
  dgatk GermlineCNVCaller --run-mode COHORT \
    --contig-ploidy-calls "${PLOIDY_OUT}-calls" \
    --intervals "$IL" --annotated-intervals "$ANNOTATED" "${INPUTS[@]}" \
    --interval-merging-rule OVERLAPPING_ONLY \
    --output "$OUT" --output-prefix "training-${NAME}-gcnv" \
    --p-alt 0.00001 --p-active 0.00001 \
    --cnv-coherence-length 10000 --class-coherence-length 10000 \
    --max-copy-number 5 --max-bias-factors 10 --mapping-error-rate 0.01 \
    --interval-psi-scale 1 --sample-psi-scale 1 --depth-correction-tau 10000 \
    --log-mean-bias-standard-deviation 0.1 --init-ard-rel-unexplained-variance 0.1 \
    --num-gc-bins 10 --gc-curve-standard-deviation 0.1 \
    --copy-number-posterior-expectation-mode HYBRID --enable-bias-factors true \
    --active-class-padding-hybrid-mode 50000 \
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

# 4. Provenance: what this model was trained on (bare-minimum metadata + template used).
{
  echo "model_name: ${NAME}"
  echo "created: $(date -u '+%Y-%m-%dT%H:%M:%SZ')"
  echo "template: ${TMPL_ROOT}/training-${TMPL_PREP}  (intervals + GC + ploidy priors)"
  echo "n_training_samples: ${#USED[@]}"
  echo "intervals: $(grep -vc '^@' "$IL")"
  echo "training_samples:"
  printf '  %s\n' "${USED[@]}"
} > "$OUT/training-${NAME}-info.txt"

echo "DONE"
echo "  model bundle: $OUT/training-${NAME}-gcnv-model  +  training-${NAME}-contig-ploidy-model"
echo "  info:         $OUT/training-${NAME}-info.txt"
echo "  case-call it: bin/gcnv_casemode_test.sh <all_bams> <case_out> ${NAME} $OUT"
