"""Integrate the orthogonal lines of evidence into a final call + concordance class.

Per (sample, gene) it gathers:
  * coverage  -- rule-based gCNV genotype (genotype.py): GT in {-1 uncallable, 0 no, 1 amp/del}
  * het       -- heterozygosity block present (hetblock.py), VALID ONLY IF MONOCLONAL (Fws)
  * faceaway  -- everted-pair proportion at curated breakpoints (>=0.025 with >=40 reads => 1;
                 0 < p < 0.025 => missing; else 0), max over the gene's breakpoints
  * naivecov  -- naive coverage-ratio block overlapping the call region (corroboration)

and emits a concordance class implementing the evidence truth table, so disagreements are
surfaced rather than averaged away:

  cov het fa | class
   1   1   1 | concordant_divergent_dup         (highest confidence)
   1   0   1 | dup_identical_copies             (het would miss it)
   1   1   0 | dup_repeat_embedded_junction
   0   1   * | het_naivecov_* dup               (gCNV silent; het co-located with a naivecov dup)
   0   0   1 | faceaway_only                    (tentative, low)

het is counted ONLY when (a) the sample is monoclonal (in a polyclonal infection ~0.5-VAF sites are
mixed strains, not duplicated copies), (b) it survives the paralog/tandem-repeat artifact
blacklist, AND (c) its divergence block spatially OVERLAPS a coverage-called dup region at the same
locus -- the gCNV dup-segment span and/or a naivecov dup block covering the gene. Requirement (c)
means het never makes a call on its own: a monoclonal block that merely falls somewhere inside the
wide call window, not overlapping the coverage evidence, does not count (the old "het-only in
window" false positives). naivecov is corroboration, not a primary line.

final_call is deliberately simple -- {amplification, amplification_tentative, deletion, no_call};
copy_estimate carries the dosage, and a best-effort structural hint (when the amplicon scorer
finds one) goes in the separate amplification_type column.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

# gene -> faceaway target_gene label (hrp2/hrp3 are deletions -> no faceaway)
FACEAWAY_TARGET = {
    "CRT": "CRT", "MDR1": "MDR1", "GCH1": "GCH1",
    "plasmepsin2": "plasmepsin", "plasmepsin3": "plasmepsin",
}


def _glob(spec: str, pattern: str) -> list[str]:
    """Per-sample files in a directory, or a single already-collated file.

    Patterns are deliberately written WITHOUT a leading dot (``*het_summary.tsv``, not
    ``*.het_summary.tsv``) so they match both ``SAMPLE.GENE.het_summary.tsv`` and a cohort-level
    ``het_summary.tsv``. That matters because Nextflow's `stageAs: 'het/*'` turns even a single
    collated file into a DIRECTORY, so it arrives here through the glob branch rather than the
    passthrough below -- and staging 2,500 x 10 per-sample files instead segfaulted bash on a
    32,000-statement stage script (exit 139).
    """
    p = Path(spec)
    if p.is_dir():
        return [str(x) for x in sorted(p.glob(pattern))]
    return [spec]


def _open(fn, newline=""):
    fn = str(fn)
    if fn.endswith(".gz"):
        return gzip.open(fn, "rt", newline=newline)
    return open(fn, newline=newline)


def load_genotype(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "*.gt.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {"gt": int(r["gt"]), "call_type": r["call_type"],
                                                 "region_dcr": r.get("region_dcr", ""),
                                                 "sample_median_dcr": r.get("sample_median_dcr", ""),
                                                 "coverage_qc": r.get("coverage_qc", ""),
                                                 "amplicon_ef": r.get("amplicon_ef", ""),
                                                 "amplicon_top_structure": r.get("amplicon_top_structure", ""),
                                                 "call_source": r.get("call_source", ""),
                                                 # span of the gCNV dup segment(s) driving the call
                                                 # (blank unless gt==1) -- for het co-localization
                                                 "cov_start": r.get("cov_start", ""),
                                                 "cov_end": r.get("cov_end", "")}
    return out


def load_faceaway_raw(spec) -> list[dict]:
    """Every faceaway breakpoint row (not just the per-gene best) -- feeds breakpoints.tsv."""
    rows = []
    for fn in _glob(spec, "*faceaway.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("kind") != "faceaway":
                    continue
                rows.append(r)
    return rows


def _copy_estimate(region_dcr: str, ploidy: int = 1) -> str:
    """Integer copy-number estimate from the region's median dCR (haploid ref: dCR ~ copy number).
    Blank when no dCR. Used for every gene, and is the primary readout for the GCH1 tandem array."""
    if region_dcr in ("", None):
        return ""
    try:
        return str(max(0, round(float(region_dcr) * ploidy)))
    except ValueError:
        return ""


def _parse_blocks(spec: str) -> list[tuple[int, int]]:
    """Parse hetblock's `blocks` column ("start-end:nsites;start-end:nsites") -> [(start, end), ...].
    Tolerates a missing/blank column and a trailing ':nsites' being absent."""
    out: list[tuple[int, int]] = []
    for part in (spec or "").split(";"):
        part = part.strip()
        if not part:
            continue
        iv = part.split(":", 1)[0]
        a, _, b = iv.partition("-")
        try:
            out.append((int(a), int(b)))
        except ValueError:
            continue
    return out


def _iv_or_empty(a: str, b: str) -> list[tuple[int, int]]:
    ia, ib = _as_int(a), _as_int(b)
    return [(ia, ib)] if ia is not None and ib is not None else []


def load_hetblock(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "*het_summary.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "present": r.get("present", "") == "True",
                    "monoclonal": r.get("monoclonal", "unknown"),
                    "fws": r.get("fws", ""),
                    "median_vaf": r.get("median_vaf", ""),
                    # divergence-block coordinates (on the gene's chrom) -- for co-localization with
                    # the coverage evidence. Blank when no block was called.
                    "block_start": r.get("block_start", ""),
                    "block_end": r.get("block_end", ""),
                    # EVERY qualifying block, "start-end:nsites" ';'-joined (hetblock's `blocks`
                    # column). A sample can carry several divergence blocks; co-location must test
                    # them all, or a gene-proximal block hides behind a denser one further along the
                    # window. Falls back to the primary block for summaries written before the
                    # column existed.
                    # `blocks` = every QUALIFYING block. For summaries written before the column
                    # existed, fall back to the primary interval ONLY when present -- back then
                    # `present` was exactly "a qualifying block exists in the window", so this keeps
                    # the meaning uniform (and a sub-threshold near-miss must not read as qualifying).
                    "blocks": _parse_blocks(r.get("blocks", ""))
                                or (_iv_or_empty(r.get("block_start", ""), r.get("block_end", ""))
                                    if r.get("present", "") == "True" else []),
                }
    return out


def load_faceaway(spec, prop_thr: float, min_reads: int) -> dict[tuple[str, str], dict]:
    """Per (sample, target_gene): max faceaway proportion + reads at that breakpoint."""
    best: dict[tuple[str, str], dict] = {}
    for fn in _glob(spec, "*faceaway.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["kind"] != "faceaway":
                    continue
                prop = r["proportion"]
                if prop == "":
                    continue
                prop = float(prop)
                key = (r["sample"], r["target_gene"])
                if key not in best or prop > best[key]["proportion"]:
                    best[key] = {"proportion": prop, "n_reads": int(r["n_reads"]),
                                 "breakpoint_id": r["breakpoint_id"]}
    # -> call
    out = {}
    for key, v in best.items():
        p, reads = v["proportion"], v["n_reads"]
        if p >= prop_thr and reads >= min_reads:
            call = 1
        elif 0 < p < prop_thr:
            call = -1  # missing / ambiguous
        else:
            call = 0
        out[key] = {**v, "call": call}
    return out


def load_naivecov(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "naivecov_summary.tsv*"):
        with _open(fn) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "call": r["call"],
                    "in_call_region": r.get("in_call_region", "") == "True",
                    "covers_gene": r.get("covers_gene", "") == "True",
                    "block_median_ratio": r.get("block_median_ratio", ""),
                    # coverage-block coordinates -- for co-localization with the het divergence block
                    "block_start": r.get("block_start", ""),
                    "block_end": r.get("block_end", ""),
                }
    return out


def load_covscan(spec) -> dict[tuple[str, str], dict]:
    """covscan_loci.tsv -> {(sample, gene): fields}.

    covscan contributes the same THREE things gCNV does, computed model-free: a per-sample QC
    tier, a targeted score over a catalogued footprint (the analogue of dcr_amplicon_elevation),
    and an unsupervised segment call (the analogue of gcnv_hmm_segment). The file is keyed on
    call-region genes, so this joins directly on (sample, gene) with no name mapping.
    """
    out = {}
    for fn in _glob(spec, "covscan_loci.tsv*"):
        with _open(fn) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "call": r.get("call", ""),               # dup/del/no_call/ambiguous/no_footprint
                    "z": r.get("z", ""),
                    "cn_est": r.get("cn_est", ""),
                    "footprint_id": r.get("footprint_id", ""),
                    "coverage_class": r.get("coverage_class", ""),  # uniform | swga_like | unknown
                    "segment_call": r.get("segment_call", ""),   # dup/del/none
                    "segment_z": r.get("segment_z", ""),
                    "segment_start": r.get("segment_start", ""),
                    "segment_end": r.get("segment_end", ""),
                    "covscan_qc": r.get("covscan_qc", ""),       # pass/marginal/noisy
                    "null_quality": r.get("null_quality", ""),   # full/provisional/unusable
                    "null_weight": r.get("null_weight", ""),     # 0-1, n_reference / null_full_n
                    # own | rescued:<donor>:r=0.82 -- a small group whose null was built from a
                    # similar well-powered group's reference samples. Admissible (its weight is
                    # capped just above the gate on purpose) but itemized, because a borrowed
                    # null is not the group's own.
                    "null_source": r.get("null_source", "own"),
                    "z_own": r.get("z_own", ""),
                }
    return out


def covscan_segment_admitted(cs: dict | None, min_cn: float = 1.3) -> bool:
    """Whether the segment line may speak. Beside an `ambiguous` footprint it needs a copy estimate
    of at least `min_cn`, so short low-copy segments are not called on their own."""
    if not cs or cs.get("call") != "ambiguous":
        return True
    try:
        return float(cs.get("cn_est", "")) >= min_cn
    except ValueError:
        return False


def covscan_rescued(cs: dict | None) -> bool:
    """Did this sample's covscan verdict come from a BORROWED null?

    Small groups fail two ways and only one is low power: reference_samples selects on dispersion,
    not CNV status, so a 29-sample group where 21 carry the same duplication builds 70% of its
    "reference" set from carriers. Borrowing a similar group's references fixes both (1/21 -> 12/21
    true carriers at zero FP on the control cohort), but the evidence is no longer the group's own,
    so it is itemized in call_source rather than silently blended in.
    """
    return bool(cs) and str(cs.get("null_source", "own")).startswith("rescued")


def covscan_usable(cs: dict | None, min_null_weight: float = 0.8) -> bool:
    """Is this sample's covscan evidence admissible at all?

    Unlike every other line integrate consumes, covscan self-reports its own reliability, and the
    Uganda CRT work says honouring it is not optional: ungated, covscan sits at 67% PPV with every
    one of its 17 false positives outside the pass tier; gated it is 91-100%. A noisy sample or a
    provisional null means covscan ABSTAINS -- which is different from covscan disagreeing.

    Gated on the CONTINUOUS null_weight rather than the `full` tier. The tier's bar is unreachable
    for a whole library-prep class: an sWGA group always falls back to covscan's --ref-min-n floor
    (50), which sits below --null-full-n (100), so it is permanently `provisional` however large it
    is. On the global 602 cohort that put 219 samples holding 24 of 53 CRT positives out of scope
    while their groups actually held 83 and 90 reference samples. Switching to weight >= 0.8 took
    that cohort from 42% sensitivity / PPV 52 to 81% / 70, and is a NO-OP on the control and hrp
    cohorts, whose groups jump straight from ~50-69 references to 300+.
    """
    if not cs:
        return False
    if cs.get("covscan_qc") not in ("pass", "marginal"):
        return False
    w = cs.get("null_weight", "")
    if w != "":
        try:
            return float(w) >= min_null_weight
        except ValueError:
            pass
    # covscan_loci.tsv written before null_weight existed
    return cs.get("null_quality") == "full"


def load_extra_regions(fn) -> tuple[list[str], dict[str, dict]]:
    """assets/extra_regions.onebased.tsv -> (genes that emit a calls.tsv row, row metadata by gene).

    `emit_call=1` is what promotes an add-on region to a first-class CALL. It is deliberately
    separate from `lines`: a region can supply evidence to another locus (chr11dup -> hrp3) without
    ever being a call of its own, and the 05-/07++ rearrangement is a call without ever being a
    call_regions locus -- so it gets no gCNV interval, no naivecov footprint and no Fws exclusion
    while still reaching calls.tsv.
    """
    genes, meta = [], {}
    with open(fn, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("gene") or r["gene"].startswith("#"):
                continue
            meta[r["gene"]] = r
            if str(r.get("emit_call", "")).strip() == "1":
                genes.append(r["gene"])
    return genes, meta


def load_delbreak_rrna(spec) -> dict[tuple[str, str], dict]:
    """Per (sample, gene): the chr05/chr07 A-type rRNA rearrangement verdict."""
    out = {}
    for fn in _glob(spec, "*.delbreak_rrna.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "present": r.get("rearrangement_present", "") == "True",
                    "type": r.get("rearrangement_type", ""),
                    "call_status": r.get("call_status", ""),
                    "breakpoint_region": r.get("breakpoint_region", ""),
                    "chr05_del_ratio": r.get("chr05_del_ratio", ""),
                    "chr07_dup_ratio": r.get("chr07_dup_ratio", ""),
                    "chr07_dup_end": r.get("chr07_dup_end", ""),
                    "chr07_extent_source": r.get("chr07_extent_source", ""),
                    "tare1_reads": r.get("tare1_reads", ""),
                    "subtelomere_covered": r.get("subtelomere_covered", "") == "True",
                }
    return out


# A rearrangement type that constitutes a confirmed mechanism, mirroring _CONFIRMED_DEL_TYPES.
_CONFIRMED_RRNA_TYPES = {
    "Chromosome 5/7 recombination",
    "Chromosome 5/7 recombination (minimal duplication)",
}
# ...of which this one rests on TARE1 alone for the chr07 side: the break healed so close to the
# rRNA that the duplicated segment is shorter than a coverage bin. Real, but a notch less supported
# than a call a measurable duplication confirms -- and TARE1 is what sWGA degrades (163 -> 0 reads
# on matched lab-strain pairs).
_TARE1_ONLY_RRNA_TYPES = {"Chromosome 5/7 recombination (minimal duplication)"}


def load_delbreak(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "*.delbreak.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "deletion_present": r.get("deletion_present", "") == "True",
                    "deletion_type": r.get("deletion_type", ""),
                    "call_status": r.get("call_status", ""),
                    "breakpoint_region": r.get("breakpoint_region", ""),
                }
    return out


# deletion_type values that constitute a confirmed breakpoint mechanism
_CONFIRMED_DEL_TYPES = {
    "Chromosome 11 recombination", "Chromosome 5 recombination", "Telomere healing",
}

# A hetblock-only region (assets/extra_regions.onebased.tsv) whose divergence corroborates a call at a
# DIFFERENT locus. hrp3 is deleted on chr13, but the 13-11++ mechanism duplicates a chr11 segment,
# and when a cross has put a divergent chr11 opposite the chimera the two copies carry het SNPs.
# The sidecar region is never a row of its own -- `genes` comes from call_regions.onebased.tsv, which does
# not contain it -- so this map is the only thing that gives it a voice.
# gene -> (sidecar region name in extra_regions.onebased.tsv, call_source / evidence-line token). The
# token travels WITH the mapping so calls.tsv and evidence.tsv cannot drift apart -- this file's
# contract is that a call=1 evidence line always has a matching call_source token.
# gene -> [(add-on region, call_source/evidence token), ...]. A LIST because one call can have
# several corroborating regions -- the 05-/07++ rearrangement has both arms.
HET_SIDECAR = {
    "hrp3": [("chr11dup", "hetblock_chr11_divergence")],
    "chr05_chr07_rearrangement": [("chr07dup", "hetblock_chr07_divergence")],
}

# The same add-on region, read by covscan instead of hetblock: pooled z over the duplicated span.
# gene -> (region name in extra_regions.onebased.tsv, call_source / evidence-line token, direction expected).
#
# Measured on the hrp cohort (1617) against the eLife Pattern-1 set, this is a CONFIRMATION line and
# must never be wired as a calling one. It adds NO unique carriers over delbreak (4 covscan-only
# calls, 0 true) and rescues NONE of delbreak's 73 indeterminates. What it does is separate the
# calls delbreak already makes: delbreak alone runs 59% precision (150 calls, 88 true), covscan
# alone 87% (55/48), and where the two AGREE, 94% (51/48). It reaches far more samples than the het
# sidecar -- admissible on 1236/1617, where het divergence exists in only 19% of carriers -- so the
# two are complementary in reach as well as in mechanism (het is coverage-independent, this is not).
# gene -> [(region, token, expected direction), ...]. chr05/chr07 gets BOTH arms: measured on the
# 2204 run, in a cluster whose null is not carrier-dominated the chr05 deletion reads z -17 to -47
# (cohort2 -17.5, cohort8 -25.0, cohort10 -46.8) -- far stronger corroboration than the chr11 arm
# ever gave hrp3. It read 0.10 in the carrier-dominated cohort12 (91% carriers), which is the
# clustering pathology, not a property of the locus.
COVSCAN_SIDECAR = {
    "hrp3": [("chr11dup", "covscan_chr11_elevation", "dup")],
    "chr05_chr07_rearrangement": [("chr05del", "covscan_chr05_depletion", "del"),
                                  ("chr07dup", "covscan_chr07_elevation", "dup")],
}

# A NON-TANDEM duplication: a segment excised from one chromosome and re-inserted on another. The
# breakpoint is already placed -- by delbreak, on a DIFFERENT gene's row -- and this map is what
# gives it a voice at the gene the moved segment actually contains.
#
# The 13-/5++ hrp3 mechanism copies chr05 ~952,668-979,203 onto chr13, and that block CONTAINS MDR1
# (957,890-962,149). delbreak already detects it (it requires both a chr5 dup ratio and discordant
# mates to chr5) and reports "Chromosome 5 recombination" on the **hrp3** row -- so the pipeline
# knew the segment had moved but never said so at MDR1, leaving those samples at coverage-only
# `amplification_tentative` for want of a breakpoint line that was sitting one row away.
#
# Why it cannot simply be fed to concordance() as the faceaway slot: everted pairs mean a TANDEM
# junction, and this is the opposite -- there is no tandem array here, so borrowing that slot would
# label the structure wrongly. It gets its own class instead.
#
# gene -> [(gene whose delbreak row carries the mechanism, deletion_type, call_source token), ...]
DELBREAK_SIDECAR = {
    "MDR1": [("hrp3", "Chromosome 5 recombination", "delbreak_chr5_transposition")],
}


def sidecar_delbreak_supports(db_src: dict | None, want_type: str) -> bool:
    """Did delbreak confirm, on the SOURCE gene's row, the mechanism that moves this gene's block?

    Requires the confirmed breakpoint type, not merely the coverage pattern: the whole value of this
    line is that a junction was PLACED, which is what the coverage lines cannot do.
    """
    if not db_src:
        return False
    return db_src.get("deletion_type", "") == want_type and bool(db_src.get("deletion_present"))


def sidecar_covscan_supports(cs: dict | None, direction: str, min_null_weight: float = 0.8) -> bool:
    """Does an add-on region's covscan verdict corroborate the call at the gene it is attached to?

    Held to covscan's OWN admission gate (covscan_usable), exactly as its per-locus lines are: a
    noisy sample or a starved null means covscan ABSTAINS here, which is not the same as covscan
    disagreeing, and must not read as evidence against the deletion.
    """
    if not covscan_usable(cs, min_null_weight):
        return False
    return cs.get("call") == direction or cs.get("segment_call") == direction


def sidecar_het_supports(het: dict | None) -> bool:
    """Is a sidecar region's divergence usable as corroboration?

    Same two conditions het has to meet anywhere else: the sample must not be polyclonal (in a mixed
    infection ~0.5-VAF sites are strains, not copies) and at least one block must have QUALIFIED.
    No co-location test -- unlike the dup path there is no coverage interval at this locus to
    co-locate WITH; the whole sidecar region IS the event, which is why it gets its own row in
    extra_regions.onebased.tsv with gene bounds spanning the window.
    """
    if not het or het.get("monoclonal") == "False":
        return False
    return bool(het.get("blocks") or het.get("present"))


def concordance(cov: int, het: bool | None, fa: int, call_type: str) -> tuple[str, str, str]:
    """Return (concordance_class, final_call, confidence) from the three primary lines.
    cov: -1/0/1 ; het: True/False/None(NA-polyclonal/absent-data) ; fa: -1/0/1."""
    cb = cov == 1
    hb = het is True
    fb = fa == 1

    if call_type == "del":
        # deletions: coverage is the primary line; faceaway/het not applicable
        if cov == 1:
            return "deletion_coverage", "deletion", "moderate"
        if cov == 0:
            return "no_deletion", "no_call", "moderate"
        return "uncallable", "no_call", "low"

    # amplifications -- the truth table.
    #
    # NOTE `hb` here is the CO-LOCALIZED het signal, not raw het presence: het counts only when its
    # divergence block spatially overlaps a coverage-called dup region (the gCNV dup segment span
    # and/or a naivecov dup block that covers the gene), computed by the caller. A het block that is
    # merely somewhere inside the wide call window -- not overlapping the coverage evidence -- is
    # NOT counted (hb=False). This kills the old "het-only floating in the window" false positives:
    # het never makes a call on its own, only when it corroborates coverage at the same locus.
    key = (cb, hb, fb)
    table = {
        (True, True, True):   ("concordant_divergent_dup", "amplification", "high"),
        (True, False, True):  ("dup_identical_copies", "amplification", "high"),
        (True, True, False):  ("dup_repeat_embedded_junction", "amplification", "moderate"),
        (True, False, False): ("coverage_only", "amplification_tentative", "low"),
        # cov(gCNV)=0 but hb=True -> the co-locating coverage was a naivecov dup block over the gene
        # (gCNV was silent / too conservative): het + naivecov agree at the SAME locus. A real, if
        # secondary, two-line dup -> low-confidence amplification. (This is NOT the old het-only:
        # het with no co-located coverage can no longer reach here -- it falls to no_evidence.)
        (False, True, True):  ("het_naivecov_faceaway_dup", "amplification", "moderate"),
        (False, True, False): ("het_naivecov_colocated_dup", "amplification", "low"),
        # Everted pairs alone are a tentative call. They can also be phi29 chimeras, hence the
        # distinct class and `low`.
        (False, False, True): ("faceaway_only", "amplification_tentative", "low"),
        (False, False, False): ("no_evidence", "no_call", "high"),
    }
    if key in table:
        return table[key]
    return "discordant", "no_call", "low"


def _as_int(v):
    try:
        return int(v)
    except (ValueError, TypeError):
        return None


def _iv_overlap(a, b, flank=0):
    """True if closed intervals a=(s,e), b=(s,e) overlap, allowing a `flank` bp gap tolerance.
    Either interval None -> False (no coordinates to test)."""
    if a is None or b is None:
        return False
    return a[0] - flank <= b[1] and b[0] - flank <= a[1]


def _sample_coverage_class(sample: str, covscan: dict | None) -> str:
    """covscan's per-sample uniformity label, read off whichever locus row carries it.

    It is a SAMPLE property, so any of that sample's covscan rows will do; the column rides along on
    covscan_loci.tsv rather than arriving as a separate file, which is what keeps this a lookup
    instead of another process input. "" when covscan did not run.
    """
    if not covscan:
        return ""
    for (s, _g), v in covscan.items():
        if s == sample and v.get("coverage_class"):
            return v["coverage_class"]
    return ""


def load_microdup(path) -> dict[tuple[str, str], dict]:
    """microdup.tsv -> {(sample, feature_name): row}, keyed on the FEATURE, not its gene.

    Deliberately keyed on `name` (e.g. GCH1_promoter) rather than `gene` (GCH1). The promoter
    duplication and the SE-Asian whole-gene GCH1 amplification are DIFFERENT EVENTS at the same
    locus -- different sizes, different continents, different mechanisms -- so folding promoter
    evidence into the GCH1 gene row would let a promoter-only carrier read as a gene amplification.
    A microdup feature therefore gets its own calls.tsv row, exactly as the 05-/07++ rearrangement
    does.
    """
    out: dict[tuple[str, str], dict] = {}
    for fn in _glob(path, "*microdup*.tsv"):
        with _open(fn) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if not r.get("sample") or not r.get("name"):
                    continue
                out[(r["sample"], r["name"])] = r
    return out


def _microdup_row(sample: str, gene: str, md: dict) -> dict:
    """One calls.tsv row for a sub-kilobase tandem duplication (microdup).

    The evidence contract mirrors every other line -- coverage AND a mechanism -- but here the
    mechanism is unusually strong and the coverage unusually weak, so the weighting is inverted
    relative to the footprint lines:

      * `n_junction` counts reads whose CLIPPED bases match the opposite edge of the segment, i.e.
        direct observation of the tandem junction. Measured on 20 carriers vs 5 non-carriers at the
        GCH1 promoter: 82.9% of junction-spanning reads matched, against 0 of 13 in non-carriers.
        A raw clip pileup is NOT this -- two repeat boundaries near that junction carry 19-23
        clipped reads per sample in carriers and non-carriers alike, and only the sequence check
        separates them.
      * the cohort z can be MEANINGLESS through no fault of the sample. Where carriers are the
        majority the baseline is the carrier level, and microdup_cohort.py says so via
        `baseline_copies_uncertain`. On the 24-sample Uganda set (83% carriers) true carriers
        scored z 0.09-4.44 against that inflated baseline. So a missing or low z with
        `baseline_copies_uncertain` set must never be read as evidence AGAINST.
    """
    call = str(md.get("final_call", "") or "")
    uncertain = str(md.get("baseline_copies_uncertain", "")).strip().lower() in ("true", "1")
    n_junc = int(md["n_junction"]) if str(md.get("n_junction", "")).lstrip("-").isdigit() else 0

    sources = []
    if n_junc > 0 and call in ("dup", "dup_tentative"):
        sources.append("microdup_junction")
    try:
        z = float(md.get("z", ""))
    except (TypeError, ValueError):
        z = None
    if call in ("dup", "dup_tentative") and not uncertain and z is not None and z > 0:
        sources.append("microdup_depth")

    if call == "dup":
        final, conf = "amplification", ("high" if n_junc > 0 and not uncertain else "moderate")
        cls = "microdup_tandem_junction" if n_junc > 0 else "microdup_coverage_only"
    elif call == "dup_tentative":
        final, conf, cls = "amplification_tentative", "low", "microdup_tentative"
    elif call == "ambiguous":
        final, conf, cls = "no_call", "low", "microdup_ambiguous"
    elif call == "no_dup":
        final, conf, cls = "no_call", ("moderate" if not uncertain else "low"), "no_microdup"
    else:
        final, conf, cls = "no_call", "low", "microdup_uncallable"

    return {
        "sample": sample, "gene": gene, "call_type": "dup", "final_call": final,
        "confidence": conf, "concordance_class": cls,
        "n_supporting_lines": len(sources),
        "copy_estimate": md.get("copy_ratio", ""),
        "amplification_type": "sub-kilobase tandem duplication",
        "call_source": "+".join(sources),
        "coverage_qc": "", "sample_median_dcr": "",
        "covscan_cn_est": "", "covscan_qc": "",
        # carried for evidence_rows, not for calls.tsv
        "microdup": md,
    }


def _rearrangement_row(sample: str, gene: str, rr: dict, hetblock: dict | None = None,
                       covscan: dict | None = None, covscan_min_null_weight: float = 0.8) -> dict:
    """One calls.tsv row for an add-on rearrangement locus (chr05/chr07 05-/07++).

    Same evidence contract as everywhere else: a call needs coverage AND a mechanism, and a depleted
    arm with no mechanism is UNCALLABLE, not negative. Class A (telomere healing with nothing
    measurably duplicated, 19% of carriers) is a full call on TARE1 alone, because for those samples
    TARE1 is the only evidence there is -- it must never read as "no duplication".
    """
    confirmed = rr["type"] in _CONFIRMED_RRNA_TYPES
    indeterminate = str(rr.get("call_status", "")).startswith("indeterminate")
    uncallable = str(rr.get("call_status", "")).startswith("uncallable")
    tare1_only = rr["type"] in _TARE1_ONLY_RRNA_TYPES

    tare1_n = int(rr["tare1_reads"]) if str(rr.get("tare1_reads", "")).isdigit() else 0
    if confirmed:
        cls = "rearrangement_minimal_dup" if tare1_only else "rearrangement_duplication"
        final = "rearrangement"
        conf = "moderate" if tare1_only else "high"
        # TARE1 marks the healed end of the duplication, so a call without a cap rests on the
        # coverage shape alone -- which a degraded subtelomere can imitate, and uncapped calls do
        # skew noisy. But cap detection is imperfect and uncapped carriers are real, so this
        # downgrades rather than withdraws.
        #
        # On an UNEVEN library the absence is not informative at all: sWGA reliably destroys the
        # TARE1 signal (matched lab-strain pairs: 163 reads -> 0), so "no cap" there means the
        # mechanism could not have been seen, which is a different statement from "the mechanism is
        # absent". Same confidence either way -- the sample is weak in both readings -- but the class
        # says WHICH, so a reader can tell an uninformative sample from a genuinely uncapped one and
        # a recalibration knows which rows to revisit.
        if not tare1_only and tare1_n == 0:
            unobservable = _sample_coverage_class(sample, covscan) == "swga_like"
            cls = ("rearrangement_duplication_cap_unobservable" if unobservable
                   else "rearrangement_duplication_no_cap")
            conf = "moderate"
    elif uncallable:
        cls, final, conf = "uncallable_provenance", "no_call", "low"
    elif indeterminate:
        cls, final, conf = "rearrangement_indeterminate", "rearrangement_tentative", "low"
    else:
        cls, final, conf = "no_rearrangement", "no_call", "moderate"

    # Corroborating add-on regions. delbreak_rrna reads raw depth against its OWN local baseline,
    # so it is immune to a carrier-contaminated cluster null -- which is exactly why it kept working
    # on run A while covscan's view of the same arms was flattened (chr05del carrier z 0.10 in a
    # 91%-carrier cluster vs -17 to -47 in clean ones). These lines therefore ADD independent
    # coverage evidence rather than duplicating delbreak_rrna's.
    hetblock = hetblock or {}
    covscan = covscan or {}
    side = []
    for region, token, direction in COVSCAN_SIDECAR.get(gene, []):
        cs = covscan.get((sample, region))
        if sidecar_covscan_supports(cs, direction, covscan_min_null_weight):
            side.append(token)
    for region, token in HET_SIDECAR.get(gene, []):
        if sidecar_het_supports(hetblock.get((sample, region))):
            side.append(token)

    sources = []
    if rr.get("chr05_del_ratio") not in ("", None) and not uncallable:
        try:
            if float(rr["chr05_del_ratio"]) <= 0.15:
                sources.append("delbreak_rrna_chr05_depletion")
        except ValueError:
            pass
    if confirmed and not tare1_only:
        sources.append("delbreak_rrna_chr07_duplication")
    if confirmed and str(rr.get("tare1_reads", "")).isdigit() and int(rr["tare1_reads"]) >= 1:
        sources.append("tare1_telomere_healing")
    sources += side
    # An independent coverage line agreeing lifts a tentative call, exactly as at hrp3 -- it never
    # decides one, since delbreak_rrna owns the mechanism.
    if side and final == "rearrangement_tentative":
        conf = "moderate"

    return {
        "sample": sample, "gene": gene, "call_type": "rearrangement",
        "final_call": final, "confidence": conf, "concordance_class": cls,
        "n_supporting_lines": len(sources), "call_source": "+".join(sources) or "NA",
        "copy_estimate": "", "amplification_type": "NA",
        "coverage_qc": "", "sample_median_dcr": "", "covscan_cn_est": "", "covscan_qc": "",
        # the mechanism detail, mirroring the delbreak columns on an hrp row
        "deletion_type": rr["type"], "breakpoint_region": rr.get("breakpoint_region", ""),
        "rrna_chr05_del_ratio": rr.get("chr05_del_ratio", ""),
        "rrna_chr07_dup_ratio": rr.get("chr07_dup_ratio", ""),
        "rrna_chr07_dup_end": rr.get("chr07_dup_end", ""),
        "rrna_chr07_extent_source": rr.get("chr07_extent_source", ""),
        "rrna_tare1_reads": rr.get("tare1_reads", ""),
        "coverage_gt": -1, "region_dcr": "", "amplicon_ef": "",
        "het_present": "", "het_monoclonal": "", "het_median_vaf": "",
        "faceaway_prop": "", "faceaway_call": 0, "faceaway_breakpoint": "",
        "naivecov_call": "", "naivecov_ratio": "", "naivecov_covers_gene": "",
        "naivecov_in_region": "",
    }


def integrate(genotype, hetblock, faceaway, naivecov, delbreak, genes, prop_thr, min_reads,
              het_cov_overlap_flank=2000, covscan=None, covscan_min_null_weight=0.8,
              delbreak_rrna=None, microdup=None, addon_genes=()):
    covscan = covscan or {}
    delbreak_rrna = delbreak_rrna or {}
    samples = sorted({s for (s, g) in genotype} | {s for (s, g) in hetblock}
                     | {s for (s, g) in naivecov} | {s for (s, g) in faceaway}
                     | {s for (s, g) in delbreak} | {s for (s, g) in covscan}
                     | {s for (s, g) in delbreak_rrna}
                     | {s for (s, g) in (microdup or {})})
    rows = []
    for s in samples:
        for gene in genes:
            # An add-on CALLED locus (extra_regions emit_call=1) is neither a deletion nor a
            # duplication locus -- the 05-/07++ event is one rearrangement with a deleted arm AND a
            # duplicated one, so neither truth table applies and it gets its own branch.
            # A microdup FEATURE is its own locus, never folded into the gene it sits in --
            # the GCH1 promoter duplication and the SE-Asian GCH1 gene amplification are
            # different events and must not be able to stand in for one another.
            md = (microdup or {}).get((s, gene))
            if md is not None:
                rows.append(_microdup_row(s, gene, md))
                continue

            rr = delbreak_rrna.get((s, gene))
            if rr is not None or (s, gene) in delbreak_rrna:
                rows.append(_rearrangement_row(s, gene, rr, hetblock, covscan,
                                               covscan_min_null_weight))
                continue
            # An add-on locus is called ONLY by its own caller. Without a result it was not tested, so
            # it gets no row: the duplication table below would report it as a confident no_call.
            if gene in addon_genes:
                continue

            gt = genotype.get((s, gene))
            call_type = gt["call_type"] if gt else ("del" if gene.lower().startswith("hrp") else "dup")
            cov = gt["gt"] if gt else -1
            coverage_qc = gt.get("coverage_qc", "") if gt else ""
            sample_median_dcr = gt.get("sample_median_dcr", "") if gt else ""
            region_dcr = gt.get("region_dcr", "") if gt else ""
            amplicon_ef = gt.get("amplicon_ef", "") if gt else ""
            amplicon_top_structure = gt.get("amplicon_top_structure", "") if gt else ""
            # how the COVERAGE line called it (gCNV HMM segment and/or dCR amplicon elevation) --
            # "segment" / "amplicon" / "segment+amplicon" / "". Kept distinct from the row-level
            # call_source below, which itemizes EVERY contributing line (see the sources list).
            coverage_method = gt.get("call_source", "") if gt else ""

            cs = covscan.get((s, gene))
            cs_ok = covscan_usable(cs, covscan_min_null_weight)
            # Two INDEPENDENT covscan lines, mirroring gCNV's pair: the footprint aggregate is the
            # targeted score (cf. dcr_amplicon_elevation) and the segment is the unsupervised run
            # (cf. gcnv_hmm_segment). Each supports only when it points the same way as the locus.
            cs_fp = cs["call"] if cs else ""
            cs_seg = cs["segment_call"] if cs else ""
            # `ambiguous` is a verdict on the FOOTPRINT aggregate only: elevated, but short of the
            # level expected of a full two-copy event. It supports nothing and does not read as a
            # negative, but the segment line is a separate scan and still speaks, subject to
            # covscan_segment_admitted. Blocking both would discard carriers that only the segment
            # line sees.
            cs_blocked = cs_fp == "ambiguous"
            cs_fp_supports = bool(cs_ok and cs_fp == call_type)
            cs_seg_ok = covscan_segment_admitted(cs)
            cs_seg_supports = bool(cs_ok and cs_seg_ok and cs_seg == call_type)

            het = hetblock.get((s, gene))
            # Resolve the QUALIFYING divergence blocks once -- they answer both "is there
            # interpretable divergence here" and "does it co-locate with the coverage call".
            # Fall back to the primary interval for a het dict without `blocks` (a summary written
            # before the column existed, or a caller building the dict by hand), but only when
            # present: back then `present` was exactly "a qualifying block exists in the window",
            # and a sub-threshold near-miss must not read as qualifying.
            het_block_ivs: list[tuple[int, int]] = []
            if het:
                het_block_ivs = list(het.get("blocks") or [])
                if not het_block_ivs and het.get("present"):
                    het_block_ivs = _iv_or_empty(het.get("block_start", ""), het.get("block_end", ""))

            if het is None:
                het_val = None
            elif het["monoclonal"] == "False":
                het_val = None  # polyclonal -> het not interpretable
            else:
                # deliberately NOT the summary's `present`, which is a gene-narrow REPORTING flag (a
                # block must reach the gene body). What makes het count as evidence is co-location
                # with the coverage interval, tested below. The two differ for a tandem amplicon that
                # ENCOMPASSES the gene: the CRT amplicon is 42 kb, so a divergence block can sit
                # inside it, downstream of the 3.1 kb gene, and still prove the copies are divergent.
                # Gating on `present` drops exactly those (e.g. 8078137476 CRT, block 424982-436560
                # inside the 398898-441000 amplicon).
                het_val = bool(het_block_ivs)

            # divergence at a sidecar region that corroborates THIS gene (hrp3 <- chr11dup).
            het_sc = HET_SIDECAR.get(gene, [])
            sidecar_region, sidecar_line = (het_sc[0] if het_sc else ("", ""))
            sidecar = hetblock.get((s, sidecar_region)) if sidecar_region else None
            sidecar_het = sidecar_het_supports(sidecar)

            # a non-tandem transposition confirmed on ANOTHER gene's delbreak row (MDR1 <- hrp3)
            db_sc = DELBREAK_SIDECAR.get(gene, [])
            tr_src, tr_type, tr_line = (db_sc[0] if db_sc else ("", "", ""))
            tr_db = delbreak.get((s, tr_src)) if tr_src else None
            sidecar_transposition = sidecar_delbreak_supports(tr_db, tr_type)

            cov_sc = COVSCAN_SIDECAR.get(gene, [])
            cs_region, cs_line, cs_dir = (cov_sc[0] if cov_sc else ("", "", ""))
            cs_side = covscan.get((s, cs_region)) if cs_region else None
            sidecar_cov = sidecar_covscan_supports(cs_side, cs_dir, covscan_min_null_weight)

            fa_key = (s, FACEAWAY_TARGET.get(gene))
            fa = faceaway.get(fa_key)
            fa_call = fa["call"] if fa else 0
            nc = naivecov.get((s, gene))
            db = delbreak.get((s, gene))

            # --- het co-localization with coverage --------------------------------------------
            # het is trusted as dup evidence ONLY when a divergence block overlaps a coverage-called
            # dup region at the SAME locus: the coverage genotype's span (gt==1 -- the gCNV dup-segment
            # span, or the scored amplicon span when the call came from amplicon elevation alone; see
            # genotype.py) and/or a naivecov dup block that covers the gene. A monoclonal het block
            # that merely sits somewhere in the wide call window -- not overlapping any coverage --
            # does not count (this is what suppresses the old het-only-in-window false positives).
            # All lines share the gene's chrom, so overlap is a pure interval test.
            #
            # EVERY qualifying block is tested (het_block_ivs, resolved above), not just the primary
            # one: a sample can carry two blocks separated by a stretch where the copies are
            # identical, and the denser one is not necessarily the one under the coverage call.
            cov_ivs = []
            if cov == 1 and gt:
                gc = (_as_int(gt.get("cov_start")), _as_int(gt.get("cov_end")))
                if gc[0] is not None and gc[1] is not None:
                    cov_ivs.append(gc)
            if nc and nc["call"] == "dup" and nc["covers_gene"]:
                ncv = (_as_int(nc.get("block_start")), _as_int(nc.get("block_end")))
                if ncv[0] is not None and ncv[1] is not None:
                    cov_ivs.append(ncv)
            het_colocated = bool(
                het_val is True and het_block_ivs
                and any(_iv_overlap(hiv, iv, het_cov_overlap_flank)
                        for hiv in het_block_ivs for iv in cov_ivs))

            deletion_type = db["deletion_type"] if db else ""
            breakpoint_region = db["breakpoint_region"] if db else ""
            db_confirmed = db_coverage = False

            # `sources` itemizes EVERY line that fired, with a distinctive per-method name, so
            # call_source and n_supporting_lines match exactly what evidence.tsv shows (rather than
            # folding the two dCR-derived coverage methods into a single "coverage"). Confidence is
            # still set by the truth table (coverage-as-one), so this changes reporting, not calls.
            if call_type == "del":
                # a deletion needs coverage + breakpoint evidence (Hathaway 2024 / MalariaGEN):
                db_confirmed = bool(db and db["deletion_type"] in _CONFIRMED_DEL_TYPES)
                db_coverage = bool(db and db["deletion_present"])
                # naivecov is a coverage line for deletions only when its del block COVERS the gene
                # (overlaps the gene body) -- same "must hit the gene, not just be in the window" rule
                # as the dup path. A confirmed breakpoint still governs the final call.
                nc_supports = bool(nc and nc["call"] == "del" and nc["covers_gene"])
                # A depleted window that delbreak could not attach a mechanism to is UNCALLABLE,
                # not negative. sWGA preserves the depletion but destroys both mechanism signals
                # (matched strain pairs: chr11 1.737 -> 0.82, TARE1 163 -> 0), so a whole sWGA
                # cohort would otherwise come back as confident hrp-intact.
                db_indeterminate = bool(db and str(db.get("call_status", "")).startswith("indeterminate"))
                # covscan is a COVERAGE line, so it joins the coverage clause -- it never confirms a
                # deletion by itself, because confirming one means placing a breakpoint and that is
                # delbreak's job. Deliberately safe against covscan's uneven per-locus reliability:
                # on the hrp benchmark its deletion line runs PPV 80% at hrp3 but only 22% at hrp2
                # (subtelomere-adjacent coverage noise), and because every branch it can reach
                # resolves to `no_call`, hrp2's error rate cannot manufacture a deletion call.
                cs_del = bool(cs_seg_supports or cs_fp_supports)
                if db_confirmed:
                    cls, final, conf = deletion_type, "deletion", "high"
                elif db_indeterminate:
                    # Checked BEFORE the generic coverage clause: "delbreak saw the coverage pattern
                    # but could not assign a mechanism" is strictly more informative than "some
                    # coverage line fired", and it is the class that carries the measured precision
                    # (33% at hrp2, 25% at hrp3). Ordering it after meant a covscan-corroborated
                    # indeterminate fell into deletion_coverage_no_breakpoint and lost the delbreak
                    # information entirely.
                    #
                    # It is NOT the empty class the old `no_call` implied: it holds **52% of all
                    # hrp2 true deletions** on the hrp benchmark, more than delbreak's confirmed
                    # class does. Burying that loses half the hrp2 truth; calling it a deletion
                    # overstates a 1-in-3. `deletion_tentative` is the honest middle and mirrors
                    # amplification_tentative.
                    cls, final, conf = "deletion_indeterminate", "deletion_tentative", "low"
                    # covscan corroboration lifts it: within hrp3's indeterminates an admissible
                    # covscan `del` runs 67% precise against the 25% baseline, and an admissible
                    # covscan NON-del was 0/7. It reaches only 13 of 67 samples (covscan abstains on
                    # the rest, and on ALL 36 hrp2 indeterminates), so it lifts rather than decides.
                    if cs_del and cs_ok:
                        conf = "moderate"
                    # Divergent chr11 copies lift it the same way, and for a reason covscan cannot
                    # supply: het is coverage-INDEPENDENT. sWGA is precisely where delbreak goes
                    # indeterminate (matched lab-strain pairs: chr11 ratio 1.737 -> 0.82, under the
                    # 1.5 cut), and every coverage line degrades with it, covscan included. Two
                    # divergent chr11 haplotypes in a monoclonal sample say chr11 is duplicated
                    # whatever the depth did.
                    #
                    # It LIFTS rather than decides, deliberately. It does not place the extra copy on
                    # chr13 -- that inference comes from hrp3 being depleted in the same sample --
                    # and its sensitivity is low: on the eLife 2024 Pattern-1 set only 21/110
                    # carriers (19%) have divergent copies, the other 81% being near-perfect
                    # duplicates. Absence is therefore not evidence against, and promoting on
                    # presence alone would be a bigger claim than the specificity has been measured
                    # to support.
                    if sidecar_het:
                        conf = "moderate"
                    # covscan over the same chr11 span lifts it too, and independently of het: it is
                    # a coverage line, so it speaks for the 81% of carriers whose duplicated copies
                    # are identical and carry no divergence at all.
                    if sidecar_cov:
                        conf = "moderate"
                elif db_coverage or cov == 1 or nc_supports or cs_del:
                    cls, final, conf = "deletion_coverage_no_breakpoint", "no_call", "low"
                else:
                    cls, final, conf = "no_deletion", "no_call", "moderate"
                # A confident "no deletion here" needs covscan to have actually looked. Where it
                # abstained (noisy sample, provisional null) the negative is weaker than the
                # moderate that gCNV alone would claim -- and at hrp2 only 26% of true deletions
                # are even admissible to covscan, so abstention is common exactly where it matters.
                # `cs is not None` guards a run WITHOUT covscan: there every row would look like an
                # abstention and every no_deletion would silently drop a notch.
                if cls == "no_deletion" and cs is not None and not cs_ok:
                    conf = "low"
                sources = []
                if cov == 1:            sources.append("gcnv_hmm_segment")
                if db_coverage:         sources.append("delbreak_coverage_pattern")
                if db_confirmed:        sources.append("delbreak_breakpoint")
                if db_indeterminate:    sources.append("delbreak_indeterminate")
                if sidecar_het:         sources.append(sidecar_line)
                if sidecar_cov:         sources.append(cs_line)
                if nc_supports:         sources.append("naive_dcr_block")
                if cs_fp_supports:      sources.append("covscan_footprint_elevation")
                if cs_seg_supports:     sources.append("covscan_segment")
                if (cs_fp_supports or cs_seg_supports) and covscan_rescued(cs):
                    sources.append("covscan_rescued_null")
            else:
                # het enters the truth table ONLY when co-localized with coverage (see above).
                cls, final, conf = concordance(cov, het_colocated, fa_call, call_type)
                # naivecov counts as a supporting line only when its dup block actually COVERS the
                # gene (encompasses the gene body), not merely that some block was the longest one in
                # the wide call window -- a longest-in-window block can sit entirely off the gene.
                nc_supports = bool(nc and nc["call"] == "dup" and nc["covers_gene"])
                sources = []
                if cov == 1:
                    # the coverage genotype itemizes into its two dCR-derived detectors
                    if "segment" in coverage_method or not coverage_method:
                        sources.append("gcnv_hmm_segment")
                    if "amplicon" in coverage_method:
                        sources.append("dcr_amplicon_elevation")
                if het_colocated:       sources.append("baf_het")
                if fa_call == 1:        sources.append("everted_pairs")
                if sidecar_transposition: sources.append(tr_line)
                if nc_supports:         sources.append("naive_dcr_block")
                if cs_fp_supports:      sources.append("covscan_footprint_elevation")
                if cs_seg_supports:     sources.append("covscan_segment")
                if (cs_fp_supports or cs_seg_supports) and covscan_rescued(cs):
                    sources.append("covscan_rescued_null")

            n_lines = len(sources)
            call_source = "+".join(sources)

            # covscan STANDALONE. When gCNV has no data for this sample at all, concordance()
            # falls through to no_call at HIGH confidence -- which is wrong if covscan supported
            # the locus on lines gCNV never got to run. Only fires when the primary coverage line
            # is absent entirely (not when gCNV ran and said 0): on QC-pass Uganda samples covscan
            # produced ZERO calls gCNV did not also make, so covscan out-voting a present gCNV is
            # uncharacterised and stays a token rather than a decision. Standalone, covscan is
            # genuinely strong -- MDR1 96%/0.5%/PPV 96, plasmepsin 100%/0.2%/PPV 98 on the
            # 1,872-sample control cohort -- but "tentative" is the honest label for a call no
            # second line has seen.
            # A placed transposition junction lifts a coverage-only dup out of `tentative`. It
            # LIFTS rather than DECIDES, on the same principle as the het/covscan sidecars: coverage
            # must already see the extra copy. The junction says the block MOVED; without an
            # elevation at this gene there is nothing here to call, and a junction alone would be
            # claiming a duplication from another locus's evidence.
            #
            # `moderate`, not `high`, and deliberately so: measured on the 2204-sample cohort only
            # 15 samples carry the junction and just 10 of those have an external MDR1 call to score
            # against (9 positive). That is a promising precision, not a validated one, and the
            # class reserves `high` for two concordant PRIMARY lines. The structure is named rather
            # than folded into the tandem vocabulary -- these copies are not in an array.
            if call_type == "dup" and sidecar_transposition and cov == 1 and cls == "coverage_only":
                cls, final, conf = "transposition_dup", "amplification", "moderate"

            if gt is None and call_type == "dup" and (cs_fp_supports or cs_seg_supports):
                cls = "covscan_only"
                final = "amplification_tentative"
                conf = "moderate" if (cs_fp_supports and cs_seg_supports) else "low"

            # Coverage-QC downgrade: on a HYPERAMPLIFIED sample (scattered sWGA over-amplification
            # the bias model can't remove), a coverage-supported dup is suspect -- a spurious spike
            # can masquerade as an amplicon -- so knock confidence down one notch. Deletions (dCR~0)
            # are unaffected by upward amplification, so this touches dup calls only.
            if call_type == "dup" and coverage_qc == "hyperamplified" and cov == 1:
                conf = {"high": "moderate", "moderate": "low", "low": "low"}[conf]

            # Coverage-QC downgrade, the LOW tail. A HYPOAMPLIFIED sample's dCR track sits near the
            # floor genome-wide, so every region reads as depleted and NO coverage-derived verdict
            # on it is worth much -- for dups either, since the same failure destroys the dynamic
            # range an elevation would need. Measured on the 74-sample IMMERSE SS cohort: the six
            # samples under 0.7 are also the six noisiest by covscan dispersion (1.42-2.48 against a
            # 0.57 cohort median), so this is a sample-quality axis confirmed on a metric computed
            # from raw depth, independent of gCNV's dCR.
            #
            # Corroboration from a NON-coverage line survives the downgrade. delbreak's breakpoint
            # is split-read evidence and faceaway's everted pairs are read-pair evidence; neither is
            # scaled by a global coverage floor, so a call one of them confirms keeps its confidence
            # and only the coverage-only calls drop. This is the point of the rule: a poor sample
            # cannot give a good coverage-based call, but corroboration can still carry it.
            corroborated = ((call_type == "del" and db_confirmed)
                            or (call_type == "dup" and (fa_call == 1 or het_colocated)))
            if coverage_qc == "hypoamplified" and not corroborated:
                conf = {"high": "moderate", "moderate": "low", "low": "low"}[conf]

            # Unconfirmed-by-covscan downgrade. On IMMERSE Uganda's QC-pass samples covscan called
            # 12 CRT dups and every one was true, while a gCNV dup that covscan did NOT second was
            # 8 true against 6 false -- PPV 100% vs 57%. So covscan's silence on a sample it is
            # entitled to speak about is real negative evidence. It DOWNGRADES rather than
            # overturns: covscan trails gCNV on recall (60% vs 100% on that tier), so most of the
            # unconfirmed calls are still real. Requires an admissible sample, an unblocked
            # verdict, and an actual dup call from covscan on neither of its two lines.
            if (call_type == "dup" and final.startswith("amplification")
                    and cs_ok and not cs_blocked
                    and cs_fp in ("no_call", "del") and cs_seg in ("none", "del")):
                conf = {"high": "moderate", "moderate": "low", "low": "low"}[conf]

            # The final_call column is kept SIMPLE: {amplification, amplification_tentative,
            # deletion, no_call}. Copy_estimate carries the dosage (the readout for tandem arrays
            # like GCH1). Any best-effort structural hint (tandem / DTD / ...) goes in the SEPARATE
            # amplification_type column when the amplicon scorer determined one -- it is often
            # undeterminable or genuinely mixed (e.g. MDR1 can be a tandem duplication AND a complex
            # transposition onto chr13 at once), so it never overrides the simple call.
            copy_estimate = _copy_estimate(region_dcr)
            # The two structures are INDEPENDENT and a sample can carry both: a tandem array at
            # MDR1 *and* a copy of the surrounding block transposed onto another chromosome. They
            # are detected by different lines (the amplicon scorer vs delbreak's junction on the
            # source gene's row), so neither may overwrite the other -- both are listed, tandem
            # first. Measured on the 2204 run: 4 samples carry both, and each has a real scored
            # amplicon (PfMDR1_dup_28, PfMDR1_dup_16, "11kb around MDR1") that a single-value
            # column would have silently discarded.
            amp_parts = []
            if final.startswith("amplification"):
                if amplicon_top_structure:
                    amp_parts.append(amplicon_top_structure)
                if sidecar_transposition:
                    amp_parts.append(f"transposition from {tr_src} ({tr_type})")
            amplification_type = " + ".join(amp_parts)

            rows.append({
                "covscan_call": cs_fp,
                "covscan_z": cs["z"] if cs else "",
                "covscan_cn_est": cs["cn_est"] if cs else "",
                "covscan_footprint_id": cs["footprint_id"] if cs else "",
                "covscan_segment_call": cs_seg,
                "covscan_segment_z": cs["segment_z"] if cs else "",
                "covscan_qc": cs["covscan_qc"] if cs else "",
                "covscan_null_quality": cs["null_quality"] if cs else "",
                "covscan_usable": "True" if cs_ok else "False",
                "covscan_segment_admitted": "True" if cs_seg_ok else "False",
                "sample": s, "gene": gene, "call_type": call_type,
                "coverage_gt": cov,
                "region_dcr": region_dcr,
                "copy_estimate": copy_estimate,
                "amplification_type": amplification_type,
                "call_source": call_source,          # itemized: gcnv_hmm_segment+dcr_amplicon_elevation+...
                "coverage_method": coverage_method,  # the gCNV genotype's own sub-method (segment/amplicon)
                "amplicon_ef": amplicon_ef,
                "amplicon_top_structure": amplicon_top_structure,
                "db_coverage": str(db_coverage) if call_type == "del" else "",
                "db_confirmed": str(db_confirmed) if call_type == "del" else "",
                "het_colocated": str(het_colocated) if call_type == "dup" else "",
                "het_present": ("" if het_val is None else str(het_val)),
                "het_monoclonal": (het["monoclonal"] if het else ""),
                "het_median_vaf": (het["median_vaf"] if het else ""),
                # sidecar divergence (a hetblock-only region corroborating THIS gene, hrp3<-chr11dup)
                "sidecar_region": sidecar_region,
                "sidecar_line": sidecar_line,
                "sidecar_het": ("True" if sidecar_het else "False") if sidecar else "",
                "sidecar_het_monoclonal": (sidecar["monoclonal"] if sidecar else ""),
                "sidecar_het_median_vaf": (sidecar["median_vaf"] if sidecar else ""),
                "sidecar_het_n_blocks": (len(sidecar["blocks"]) if sidecar else ""),
                # non-tandem transposition confirmed on another gene's delbreak row (MDR1<-hrp3)
                "sidecar_transposition_source": tr_src,
                "sidecar_transposition_line": tr_line,
                "sidecar_transposition": ("True" if sidecar_transposition else "False") if tr_db else "",
                "sidecar_transposition_type": (tr_db.get("deletion_type", "") if tr_db else ""),
                "sidecar_transposition_breakpoint": (tr_db.get("breakpoint_region", "") if tr_db else ""),
                "sidecar_covscan_region": cs_region,
                "sidecar_covscan_line": cs_line,
                "sidecar_covscan": ("True" if sidecar_cov else "False") if cs_side else "",
                "sidecar_covscan_call": (cs_side["call"] if cs_side else ""),
                "sidecar_covscan_z": (cs_side.get("z", "") if cs_side else ""),
                "sidecar_covscan_cn_est": (cs_side.get("cn_est", "") if cs_side else ""),
                "sidecar_covscan_qc": (cs_side.get("covscan_qc", "") if cs_side else ""),
                "faceaway_prop": (f"{fa['proportion']:.4f}" if fa else ""),
                "faceaway_call": fa_call,
                "faceaway_breakpoint": (fa["breakpoint_id"] if fa else ""),
                "naivecov_call": (nc["call"] if nc else ""),
                "naivecov_in_region": (str(nc["in_call_region"]) if nc else ""),
                "naivecov_covers_gene": (str(nc["covers_gene"]) if nc else ""),
                "naivecov_ratio": (nc["block_median_ratio"] if nc else ""),
                "deletion_type": deletion_type,
                "breakpoint_region": breakpoint_region,
                "n_supporting_lines": n_lines,
                "concordance_class": cls,
                "final_call": final,
                "confidence": conf,
                "sample_median_dcr": sample_median_dcr,
                "coverage_qc": coverage_qc,
            })
    return rows


# --- tidy output tables (replaces the old single wide integrated_calls.tsv) ---
CALLS_COLS = ["sample", "gene", "call_type", "final_call", "confidence", "concordance_class",
              "n_supporting_lines", "copy_estimate", "amplification_type", "call_source",
              "coverage_qc", "sample_median_dcr",
              # covscan's independent copy estimate is kept ALONGSIDE copy_estimate rather than
              # merged into it: they are derived from different data (footprint aggregate vs dCR)
              # and disagreeing is informative. covscan_qc is covscan's own tier, distinct from
              # coverage_qc, which is gCNV's.
              "covscan_cn_est", "covscan_qc"]
EVIDENCE_COLS = ["sample", "gene", "line", "call", "value", "detail"]
BREAKPOINTS_COLS = ["sample", "target_gene", "breakpoint_id", "chrom", "n_reads", "proportion", "n_evidence"]


def evidence_rows(row: dict) -> list[dict]:
    """Explode one integrated (sample,gene) row into long-format evidence lines -- one per line of
    evidence that actually has data. `call` is the per-line verdict (1 support / 0 against /
    -1 ambiguous / NA not-interpretable), `value` its key numeric, `detail` free-text context."""
    s, g = row["sample"], row["gene"]
    out = []

    def add(line, call, value, detail):
        out.append({"sample": s, "gene": g, "line": line, "call": call, "value": value, "detail": detail})

    # The `line` labels match the call_source tokens exactly, so a call=1 line here <-> a token in
    # calls.tsv call_source <-> +1 in n_supporting_lines.
    md = row.get("microdup")
    if md is not None:
        nj = md.get("n_junction", "")
        uncertain = str(md.get("baseline_copies_uncertain", "")).strip().lower() in ("true", "1")
        src = row.get("call_source", "")
        add("microdup_junction", 1 if "microdup_junction" in src else 0, nj,
            f"reads whose clipped bases match the opposite edge; final_call={md.get('final_call','')}")
        # NA, not 0, when the baseline is the carrier level: covscan-style depth evidence cannot
        # speak here, and scoring it as evidence AGAINST would penalise exactly the high-prevalence
        # cohorts this line exists for.
        add("microdup_depth", "NA" if uncertain else (1 if "microdup_depth" in src else 0),
            md.get("z", ""),
            f"baseline={md.get('baseline_ratio','')} null={md.get('null_source','')}"
            + (" BASELINE COPIES UNCERTAIN" if uncertain else ""))
        return out

    cov_method = row.get("coverage_method", "")

    # gCNV HMM segment (the coverage genotype). call=1 only when a segment actually drove it (an
    # amplicon-only rescue reports coverage_gt=1 but is credited to dcr_amplicon_elevation below).
    if row["coverage_gt"] != -1 or row["region_dcr"] != "":
        seg_call = 1 if ("segment" in cov_method or (row["coverage_gt"] == 1 and cov_method == "")) else 0
        add("gcnv_hmm_segment", seg_call, row["region_dcr"],
            f"copy~{row['copy_estimate']}; qc={row['coverage_qc']}; gcnv_gt={row['coverage_gt']}")
    # dCR amplicon elevation (dup only): dCR elevated over a curated amplicon structure.
    if row["amplicon_ef"] != "":
        add("dcr_amplicon_elevation", 1 if "amplicon" in cov_method else 0, row["amplicon_ef"],
            row["amplicon_top_structure"])
    # BAF het divergence block (interpretable only when monoclonal; COUNTS only when its block
    # overlaps the coverage evidence -- call is 1 only when present AND co-located, else 0).
    if row["het_present"] != "" or row["het_monoclonal"] != "":
        if row["het_present"] == "":
            hcall = "NA"
        elif row["het_present"] == "True":
            hcall = 1 if row.get("het_colocated") == "True" else 0
        else:
            hcall = 0
        add("baf_het", hcall, row["het_median_vaf"],
            f"monoclonal={row['het_monoclonal']}; colocated_with_coverage={row.get('het_colocated', '')}")
    # everted read pairs (faceaway) at the gene's best breakpoint
    if row["faceaway_prop"] != "" or row["faceaway_call"]:
        add("everted_pairs", row["faceaway_call"], row["faceaway_prop"], row["faceaway_breakpoint"])
    # NON-TANDEM transposition: delbreak placed a junction on ANOTHER gene's row whose moved block
    # contains this gene. Emitted whenever delbreak had an opinion on the source row, so a sample
    # where the mechanism was looked for and NOT found reads as call=0 rather than silence.
    if row.get("sidecar_transposition", "") != "":
        add(row["sidecar_transposition_line"],
            1 if row["sidecar_transposition"] == "True" else 0,
            row.get("sidecar_transposition_type", ""),
            f"source={row['sidecar_transposition_source']}; "
            f"breakpoint={row.get('sidecar_transposition_breakpoint', '')}")
    # naive dCR-ratio block (naivecov)
    if row["naivecov_call"] != "":
        # call=1 must mean "this line SUPPORTED the call", so it mirrors nc_supports in integrate():
        # the block covers the gene AND points the same direction as the locus. covers_gene alone is
        # not enough -- a naivecov DEL over a dup locus (or a dup over hrp2/hrp3) covers the gene
        # without supporting anything, and reporting call=1 there breaks this file's contract that a
        # call=1 line always has a matching call_source token.
        nc_ok = (row["naivecov_covers_gene"] == "True"
                 and row["naivecov_call"] == row["call_type"])
        add("naive_dcr_block", 1 if nc_ok else 0, row["naivecov_ratio"],
            f"{row['naivecov_call']}; covers_gene={row['naivecov_covers_gene']}; in_region={row['naivecov_in_region']}")
    # covscan, model-free coverage. TWO lines, mirroring gCNV's pair. Both report NA when the
    # sample is inadmissible by covscan's own QC -- an abstention, not a disagreement. The footprint
    # line is also NA when its verdict is `ambiguous`; the segment line is then NA only if its copy
    # estimate is too low (covscan_segment_admitted).
    if row.get("covscan_call", "") or row.get("covscan_segment_call", ""):
        usable = row.get("covscan_usable") == "True"
        blocked = row.get("covscan_call") == "ambiguous"
        if row.get("covscan_call", "") not in ("", "no_footprint"):
            fcall = "NA" if (not usable or blocked) else (
                1 if row["covscan_call"] == row["call_type"] else 0)
            add("covscan_footprint_elevation", fcall, row.get("covscan_z", ""),
                f"{row['covscan_call']}; cn~{row.get('covscan_cn_est', '')}; "
                f"footprint={row.get('covscan_footprint_id', '')}; "
                f"qc={row.get('covscan_qc', '')}/{row.get('covscan_null_quality', '')}")
        if row.get("covscan_segment_call", ""):
            scall = "NA" if (not usable or row.get("covscan_segment_admitted") == "False") else (
                1 if row["covscan_segment_call"] == row["call_type"] else 0)
            add("covscan_segment", scall, row.get("covscan_segment_z", ""),
                f"{row['covscan_segment_call']}; qc={row.get('covscan_qc', '')}"
                f"/{row.get('covscan_null_quality', '')}")
    # An add-on REARRANGEMENT row (chr05/chr07) carries deletion_type/breakpoint_region too, but its
    # evidence is delbreak_rrna's, not delbreak's. Emitting the hrp tokens here produced call=0 lines
    # whose names appear in no call_source -- breaking this file's contract that the two match
    # exactly -- so the rearrangement gets its own itemisation and returns before the hrp branch.
    if row.get("call_type") == "rearrangement":
        toks = set(str(row.get("call_source", "")).split("+"))
        # add-on corroboration (covscan on both arms, hetblock on the duplicated one). Emitted only
        # when it FIRED, since a row carries no per-region detail for the ones that did not.
        for _region, tok, _dir in COVSCAN_SIDECAR.get(row.get("gene", ""), []):
            if tok in toks:
                add(tok, 1, "", "add-on region corroborates the rearrangement")
        for _region, tok in HET_SIDECAR.get(row.get("gene", ""), []):
            if tok in toks:
                add(tok, 1, "", "divergent copies at the duplicated arm")
        add("delbreak_rrna_chr05_depletion",
            1 if "delbreak_rrna_chr05_depletion" in toks else 0,
            row.get("rrna_chr05_del_ratio", ""), "chr05 arm vs local baseline")
        add("delbreak_rrna_chr07_duplication",
            1 if "delbreak_rrna_chr07_duplication" in toks else 0,
            row.get("rrna_chr07_dup_ratio", ""),
            f"extent {row.get('rrna_chr07_dup_end', '')} "
            f"({row.get('rrna_chr07_extent_source', '')}); {row.get('breakpoint_region', '')}")
        add("tare1_telomere_healing",
            1 if "tare1_telomere_healing" in toks else 0,
            row.get("rrna_tare1_reads", ""), row.get("deletion_type", ""))
        return out
    # delbreak deletion mechanism (del genes): coverage pattern + confirmed breakpoint, itemized to
    # match the call_source tokens.
    if row["deletion_type"] != "" or row["breakpoint_region"] != "":
        add("delbreak_coverage_pattern", 1 if row.get("db_coverage") == "True" else 0, "",
            row["breakpoint_region"])
        add("delbreak_breakpoint", 1 if row["deletion_type"] in _CONFIRMED_DEL_TYPES else 0, "",
            row["deletion_type"])
    # divergence at a sidecar region (hrp3 <- chr11dup): coverage-independent corroboration of the
    # duplication half of the mechanism. NA when the sidecar sample is polyclonal, since ~0.5-VAF
    # sites there are mixed strains rather than divergent copies.
    # guarded on the DATA, not the mapping: with no hetblock run (or no summary for the sidecar
    # region) the line is absent, the same way baf_het is -- not a silent 0 that would read as
    # "the sidecar looked and saw nothing".
    if row.get("sidecar_het", "") != "":
        scall = "NA" if row.get("sidecar_het_monoclonal") == "False" else (
            1 if row.get("sidecar_het") == "True" else 0)
        add(row["sidecar_line"], scall, row.get("sidecar_het_median_vaf", ""),
            f"region={row['sidecar_region']}; blocks={row.get('sidecar_het_n_blocks', '')}; "
            f"monoclonal={row.get('sidecar_het_monoclonal', '')}")
    # the same add-on region read by COVERAGE (covscan pooled z over the duplicated span). NA when
    # covscan abstains under its own QC gate -- an abstention, not a disagreement.
    if row.get("sidecar_covscan", "") != "":
        ccall = 1 if row["sidecar_covscan"] == "True" else (
            "NA" if row.get("sidecar_covscan_qc") not in ("pass", "marginal") else 0)
        add(row["sidecar_covscan_line"], ccall, row.get("sidecar_covscan_z", ""),
            f"region={row['sidecar_covscan_region']}; {row.get('sidecar_covscan_call', '')}; "
            f"cn~{row.get('sidecar_covscan_cn_est', '')}; qc={row.get('sidecar_covscan_qc', '')}")
    return out


def _write_tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def concat_amplicon(spec, out: Path) -> int:
    """Concatenate the per-sample *.amplicon_scores.tsv into one long table (single header)."""
    files = _glob(spec, "*.amplicon_scores.tsv")
    header = None
    n = 0
    with open(out, "w") as fo:
        for fn in files:
            with open(fn) as fh:
                lines = fh.read().splitlines()
            if not lines:
                continue
            if header is None:
                header = lines[0]
                fo.write(header + "\n")
            for l in lines[1:]:
                fo.write(l + "\n")
                n += 1
    if header is None:
        _write_tsv(out, ["sample", "target_gene", "breakpoint_id", "elevation_fraction", "rank"], [])
    return n


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--genotype", help="dir/file of *.gt.tsv (coverage genotypes)")
    p.add_argument("--hetblock", help="dir/file of *.het_summary.tsv")
    p.add_argument("--faceaway", help="dir/file of *.faceaway.tsv")
    p.add_argument("--naivecov", help="naivecov_summary.tsv")
    p.add_argument("--delbreak", help="dir/file of *.delbreak.tsv (hrp2/hrp3 deletion breakpoints)")
    p.add_argument("--covscan", help="covscan_loci.tsv (model-free coverage scan)")
    p.add_argument("--microdup",
                   help="microdup.tsv -- sub-kilobase tandem duplications. Each FEATURE becomes its "
                        "own (sample, gene) row rather than folding into the gene it sits in.")
    p.add_argument("--covscan-min-null-weight", type=float, default=0.8,
                   help="minimum covscan null_weight (n_reference / null_full_n) for its evidence "
                        "to be admitted. Replaces gating on the `full` tier, whose bar no sWGA "
                        "group can reach -- see covscan_usable().")
    p.add_argument("--amplicon", help="dir/file of *.amplicon_scores.tsv (collected into one table)")
    p.add_argument("--call-regions", required=True)
    p.add_argument("--extra-regions",
                   help="assets/extra_regions.onebased.tsv -- add-on loci. Rows with emit_call=1 get their "
                        "own calls.tsv row (only for samples their caller tested) WITHOUT being call_regions loci (no gCNV interval, no "
                        "naivecov footprint, no Fws exclusion).")
    p.add_argument("--delbreak-rrna",
                   help="dir/file of *.delbreak_rrna.tsv (chr05/chr07 A-type rRNA rearrangement)")
    p.add_argument("--faceaway-proportion-threshold", type=float, default=0.025)
    p.add_argument("--faceaway-min-reads", type=int, default=40)
    p.add_argument("--het-cov-overlap-flank", type=int, default=2000,
                   help="bp tolerance when testing whether a het block overlaps the coverage evidence")
    p.add_argument("--outdir", default=".", help="directory for the tidy output tables")
    args = p.parse_args(argv)

    genes, addon_genes = [], []
    with open(args.call_regions, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes.append(r["gene"])
    if args.extra_regions:
        extra_genes, _meta = load_extra_regions(args.extra_regions)
        addon_genes = [g for g in extra_genes if g not in genes]
        genes += addon_genes

    gt = load_genotype(args.genotype) if args.genotype else {}
    het = load_hetblock(args.hetblock) if args.hetblock else {}
    fa = load_faceaway(args.faceaway, args.faceaway_proportion_threshold, args.faceaway_min_reads) if args.faceaway else {}
    nc = load_naivecov(args.naivecov) if args.naivecov else {}
    db = load_delbreak(args.delbreak) if args.delbreak else {}
    cs = load_covscan(args.covscan) if args.covscan else {}
    mdup = load_microdup(args.microdup) if args.microdup else {}
    # dict.fromkeys, not a comprehension against `genes`: the keys are (sample, feature), so a
    # naive `if g not in genes` tests the UNMUTATED list and appends the same feature once per
    # sample -- 24 copies of GCH1_promoter, and 24x every row in calls.tsv.
    for g in dict.fromkeys(g for (_s, g) in mdup):
        if g not in genes:
            genes.append(g)
    dbr = load_delbreak_rrna(args.delbreak_rrna) if args.delbreak_rrna else {}

    rows = integrate(gt, het, fa, nc, db, genes, args.faceaway_proportion_threshold,
                     args.faceaway_min_reads, het_cov_overlap_flank=args.het_cov_overlap_flank,
                     covscan=cs, covscan_min_null_weight=args.covscan_min_null_weight,
                     delbreak_rrna=dbr, microdup=mdup, addon_genes=addon_genes)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # 1. calls.tsv -- headline decision per (sample, gene)
    _write_tsv(outdir / "calls.tsv", CALLS_COLS, rows)
    # 2. evidence.tsv -- long-format, one row per line of evidence with data
    ev = [e for r in rows for e in evidence_rows(r)]
    _write_tsv(outdir / "evidence.tsv", EVIDENCE_COLS, ev)
    # 3. breakpoints.tsv -- raw everted-pair (faceaway) evidence at every candidate junction
    bp = load_faceaway_raw(args.faceaway) if args.faceaway else []
    _write_tsv(outdir / "breakpoints.tsv", BREAKPOINTS_COLS, bp)
    # 4. amplicon_scores.tsv -- collected per-candidate amplicon scores across all samples
    n_amp_scores = concat_amplicon(args.amplicon, outdir / "amplicon_scores.tsv") if args.amplicon else 0

    n_pos = sum(1 for r in rows if r["final_call"] in ("amplification", "deletion"))
    print(f"integrate: {len(rows)} (sample,gene) calls, {n_pos} positive; "
          f"{len(ev)} evidence rows; {len(bp)} breakpoint rows; {n_amp_scores} amplicon scores "
          f"-> {outdir}/", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
