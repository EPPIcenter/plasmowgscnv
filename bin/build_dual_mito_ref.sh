#!/usr/bin/env bash
# Build a reference carrying both Plasmodium mitochondrion contig names, so Delly, GATK gCNV and the
# het caller accept BAMs aligned to either naming in a single run.
#
# The same 5967 bp mitochondrion (GenBank M76611) is named Pf_M76611 in some Pf3D7 v3 references and
# Pf3D7_MIT_v3 in others. Delly and GATK require every BAM @SQ contig to be present in the reference
# and abort otherwise, so BAMs with different names cannot share one reference.
#
# This appends the mitochondrion under whichever requested name(s) the base reference is missing. A
# BAM's contigs need only be a subset of the reference, so the extra contig is inert. Both names are
# listed in `delly_exclude_contigs`, and all other sequence is unchanged, so calls are not affected.
#
# Point --genome_fnp at the output. Run once and reuse.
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

# Use whichever requested mito name is already in the base as the sequence source; if none is, fall
# back to any 5967 bp contig (the Pf mito length).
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
