#!/usr/bin/env bash
# Build a reference carrying BOTH Plasmodium mitochondrion contig names, so Delly / GATK gCNV /
# the het caller accept BAMs from BOTH reference eras in a SINGLE run.
#
# Why: over years of processing, the reference mitochondrion contig was renamed between eras --
# Pf_M76611 <-> Pf3D7_MIT_v3 -- but it is the SAME 5967 bp sequence (GenBank M76611, which PlasmoDB
# labels Pf3D7_MIT_v3), and the 14 nuclear chromosomes + apicoplast are byte-identical in length
# between the two references (verified: same Pf3D7 v3 assembly). Delly, like GATK, requires every
# BAM @SQ contig to be present in --genome and ABORTS otherwise ("BAM file chromosome X is NOT
# present in your reference file"), so a mixed-era cohort cannot share one reference.
#
# This appends the mitochondrion under whichever requested name(s) the base reference is missing,
# producing a SUPERSET reference that satisfies every BAM (a BAM's contigs need only be a subset of
# the reference; extra reference contigs are inert). The mito is excluded from Delly anyway via
# `delly_exclude_contigs` (both names are listed there), so the duplicate contig is never analysed
# -- it exists solely to pass the contig check. Nuclear/apicoplast sequence is untouched, so calls
# are identical to running each era against its own reference.
#
# Point --genome_fnp at the output; it fixes the whole pipeline (gCNV/het hit the same check), not
# just Delly. Run once and reuse.
#
# Usage: build_dual_mito_ref.sh <base_ref.fasta> <out_ref.fasta> [mito_name ...]
#   mito names default to: Pf_M76611 Pf3D7_MIT_v3
# Needs samtools (env pf_cnv); builds a GATK .dict too if gatk/picard is on PATH (env pf_cnv_gatk).
set -euo pipefail

BASE=${1:?usage: build_dual_mito_ref.sh <base_ref.fasta> <out_ref.fasta> [mito_name ...]}
OUT=${2:?output reference fasta path}
shift 2
MITO_NAMES=("$@")
[ "${#MITO_NAMES[@]}" -gt 0 ] || MITO_NAMES=(Pf_M76611 Pf3D7_MIT_v3)

[ -e "${BASE}.fai" ] || samtools faidx "$BASE"

# Which requested mito name is already in the base? Use its sequence as the source of truth; if
# none is named, fall back to any 5967 bp contig (the Pf mito length).
src=""
for n in "${MITO_NAMES[@]}"; do
    if cut -f1 "${BASE}.fai" | grep -qx "$n"; then src="$n"; break; fi
done
if [ -z "$src" ]; then
    src=$(awk '$2==5967{print $1; exit}' "${BASE}.fai" || true)
fi
[ -n "$src" ] || { echo "ERROR: no mitochondrion contig found in $BASE (none of ${MITO_NAMES[*]}, no 5967 bp contig)" >&2; exit 1; }
echo "build_dual_mito_ref: source mito contig = $src" >&2

cp "$BASE" "$OUT"
for n in "${MITO_NAMES[@]}"; do
    if cut -f1 "${BASE}.fai" | grep -qx "$n"; then
        echo "build_dual_mito_ref: $n already present, skipping" >&2
    else
        echo "build_dual_mito_ref: appending mito as $n" >&2
        samtools faidx "$BASE" "$src" | sed "1s/.*/>$n/" >> "$OUT"
    fi
done

samtools faidx "$OUT"

# GATK .dict (pipeline derives it by stripping the FASTA extension: ref.fasta -> ref.dict)
DICT="${OUT%.fasta}"; DICT="${DICT%.fa}.dict"
if command -v gatk >/dev/null 2>&1; then
    rm -f "$DICT"
    gatk CreateSequenceDictionary -R "$OUT" -O "$DICT" >/dev/null 2>&1 \
        && echo "build_dual_mito_ref: wrote $DICT" >&2 \
        || echo "build_dual_mito_ref: WARN gatk CreateSequenceDictionary failed; build $DICT manually for gCNV" >&2
else
    echo "build_dual_mito_ref: gatk not on PATH; skipped .dict (only needed for gCNV -- activate pf_cnv_gatk and run: gatk CreateSequenceDictionary -R $OUT -O $DICT)" >&2
fi

echo "build_dual_mito_ref: done -> $OUT (point --genome_fnp here)" >&2
