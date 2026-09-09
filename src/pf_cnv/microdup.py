#!/usr/bin/env python
"""Per-sample caller for SUB-KILOBASE tandem duplications, where every footprint tool fails.

WHY A SEPARATE MODULE. The GCH1 promoter duplication is ~437 bp. That is smaller than one covscan
window (500 bp), 14x below `--fine-min-span` (6000) and 46x below `--min-span` (20000), so covscan,
naivecov and the amplicon scorer all average it into their surroundings and report nothing. It is
also intrinsically low-coverage -- the promoter is AT-rich and NON-carriers read only 0.20-0.64 of
the chr12 flank across it -- so a caller here must normalise to the LOCAL single-copy level and can
never assume the flank level or a flat 2x. Both properties are generic to sub-kb features, so this
module is driven by `assets/microdup_regions.onebased.tsv` rather than hard-coded to GCH1.

WHAT IT MEASURES, and why each piece is null-free. Everything below is computed inside one sample,
so carrier prevalence in the cohort cannot touch it -- which matters because this event runs to
~97% in Malawi and a cohort-normalised caller would take the duplicated state as its baseline.

  1. `ratio`  -- median depth over the segment / median depth over the local flank. Null-free, but
     locus-offset: it is NOT 2.0 for a carrier, because the segment's single-copy level is itself
     well below the flank. Interpreted only against `step_up`/`step_down` below, or against the
     cohort baseline that microdup_cohort.py estimates.
  2. `step_up` / `step_down` -- depth just INSIDE each edge over depth just OUTSIDE it. A tandem
     unit shows a sharp rise at the left edge and a matching fall at the right, and these are
     ratios of neighbouring windows so a locus-wide coverage offset cancels. Requiring BOTH is what
     separates a real segment from a general depth wobble.
  3. `n_junction` -- reads clipped at one edge whose CLIPPED PORTION matches reference at the other
     edge. This is the direct evidence of tandem head-to-tail structure and it is the most specific
     signal available: measured on 20 carriers vs 5 non-carriers, 82.9% of reads clipped at the left
     edge carried a head matching sequence ending at the right edge, against 0 of 13 in
     non-carriers.

  A raw clip pileup is NOT enough on its own and this module never uses one. At GCH1 two positions
  40-90 bp from the real junction (973,505 / 973,530) carry 19-23 clipped reads per sample in
  CARRIERS AND NON-CARRIERS ALIKE -- generic repeat boundaries. Only the sequence check separates
  them, which is why `n_junction` requires the match and not merely the clip.

The cohort stage (microdup_cohort.py) then builds a null from the samples this stage calls likely
NEGATIVE, within whole-genome clusters, and requires both signals to agree.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import statistics as st
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import pysam

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
REF_CONSUMING = set("MDN=X")


# ---------------------------------------------------------------- regions


def read_regions(fn: str | Path) -> list[dict]:
    """assets/microdup_regions.onebased.tsv -> list of feature dicts (kept 1-based as written)."""
    out = []
    opener = gzip.open if str(fn).endswith(".gz") else open
    with opener(fn, "rt", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("name") or str(r["name"]).startswith("#"):
                continue
            out.append({
                "name": r["name"], "gene": r.get("gene", ""), "chrom": r["chrom"],
                "start": int(r["dup_start"]), "end": int(r["dup_end"]),
                "flank_start": int(r["flank_start"]), "flank_end": int(r["flank_end"]),
                "junction_tol": int(r.get("junction_tol") or 60),
            })
    return out


# ---------------------------------------------------------------- depth


def depth_profile(bam: pysam.AlignmentFile, chrom: str, start: int, end: int,
                  min_mapq: int) -> dict[int, int]:
    """1-based position -> read depth over [start, end], MAPQ-filtered.

    Built from the CIGAR rather than pysam's pileup so it stays linear in reads instead of in
    positions -- these windows are small but a cohort pass repeats them thousands of times.
    """
    cov = {p: 0 for p in range(start, end + 1)}
    for aln in bam.fetch(chrom, start - 1, end):
        if aln.is_unmapped or aln.is_duplicate or aln.mapping_quality < min_mapq:
            continue
        for blk_start, blk_end in aln.get_blocks():          # 0-based half-open, ref coords
            lo = max(blk_start + 1, start)
            hi = min(blk_end, end)
            for p in range(lo, hi + 1):
                cov[p] += 1
    return cov


def _med(xs) -> float:
    xs = [x for x in xs if x is not None]
    return float(st.median(xs)) if xs else 0.0


def step_ratios(cov: dict[int, int], start: int, end: int, pad: int, edge: int
                ) -> tuple[float, float, float]:
    """(inside_median, step_up, step_down).

    `pad` keeps the inside window clear of the edges: a depth step cannot be sharper than a read
    span, so the first and last ~read-length of the segment are a ramp, not a plateau. Measured at
    GCH1 the 10-90% transition is 170-280 bp wide REGARDLESS of smoothing, because reads are 98 bp
    -- so sampling the plateau means standing well inside it.
    """
    inside = _med([cov.get(p, 0) for p in range(start + pad, end - pad + 1)])
    left_out = _med([cov.get(p, 0) for p in range(start - edge - pad, start - pad + 1)])
    right_out = _med([cov.get(p, 0) for p in range(end + pad, end + edge + pad + 1)])
    up = inside / left_out if left_out > 0 else float("inf") if inside > 0 else 0.0
    down = inside / right_out if right_out > 0 else float("inf") if inside > 0 else 0.0
    return inside, up, down


# ---------------------------------------------------------------- junction


def clipped_parts(aln) -> tuple[str | None, str | None, int, int]:
    """(head_clip, tail_clip, ref_start_1based, ref_end_1based) for a soft-clipped read."""
    m = CIGAR_RE.findall(aln.cigarstring or "")
    if not m:
        return None, None, 0, 0
    seq = aln.query_sequence or ""
    ref_start = aln.reference_start + 1
    ref_end = aln.reference_start + sum(int(n) for n, o in m if o in REF_CONSUMING)
    head = seq[: int(m[0][0])] if m[0][1] == "S" else None
    tail = seq[-int(m[-1][0]):] if m[-1][1] == "S" else None
    return head, tail, ref_start, ref_end


def _suffix_match(query: str, target: str, min_len: int) -> int:
    """Longest suffix of `query` (>= min_len) occurring in `target`; 0 if none."""
    for n in range(len(query), min_len - 1, -1):
        if query[-n:] in target:
            return n
    return 0


def _prefix_match(query: str, target: str, min_len: int) -> int:
    for n in range(len(query), min_len - 1, -1):
        if query[:n] in target:
            return n
    return 0


def junction_reads(bam: pysam.AlignmentFile, fasta: pysam.FastaFile, chrom: str,
                   start: int, end: int, tol: int, min_clip: int, min_match: int,
                   min_mapq: int, ctx: int = 150) -> tuple[int, int]:
    """(n_junction, n_clipped_at_edge) for a TANDEM head-to-tail unit.

    In a tandem duplication of [start, end] the copies are joined end -> start, so a read running
    off the LEFT edge has a head that came from the sequence ENDING at `end`, and a read running off
    the RIGHT edge has a tail continuing from the sequence STARTING at `start`. Requiring the
    clipped bases to actually match the opposite edge is what makes this specific: raw clip pileups
    at GCH1 include repeat boundaries that are just as strong in non-carriers.
    """
    left_ctx = fasta.fetch(chrom, start - 1, start - 1 + ctx).upper()
    right_ctx = fasta.fetch(chrom, max(end - ctx, 0), end).upper()
    n_junc = n_clip = 0
    for aln in bam.fetch(chrom, max(start - tol - 200, 0), end + tol + 200):
        if aln.is_unmapped or aln.is_duplicate or aln.mapping_quality < min_mapq:
            continue
        head, tail, rs, re_ = clipped_parts(aln)
        if head and len(head) >= min_clip and abs(rs - start) <= tol:
            n_clip += 1
            if _suffix_match(head.upper(), right_ctx, min_match):
                n_junc += 1
        if tail and len(tail) >= min_clip and abs(re_ - end) <= tol:
            n_clip += 1
            if _prefix_match(tail.upper(), left_ctx, min_match):
                n_junc += 1
    return n_junc, n_clip


# ---------------------------------------------------------------- per-sample result


@dataclass
class MicroDupResult:
    sample: str
    name: str
    gene: str
    chrom: str
    dup_start: int
    dup_end: int
    span_bp: int
    inside_depth: float
    flank_depth: float
    ratio: float
    step_up: float
    step_down: float
    n_junction: int
    n_clipped_edge: int
    likely_call: str
    reason: str


def analyze(bam_fn: str, fasta_fn: str, sample: str, region: dict, *, min_mapq: int = 20,
            pad: int = 60, edge: int = 250, min_clip: int = 15, min_match: int = 15,
            min_step: float = 1.5, min_junction: int = 2, min_flank_depth: float = 5.0
            ) -> MicroDupResult:
    chrom, start, end = region["chrom"], region["start"], region["end"]
    with pysam.AlignmentFile(bam_fn, "rb") as bam, pysam.FastaFile(fasta_fn) as fa:
        cov = depth_profile(bam, chrom, start - edge - pad - 10, end + edge + pad + 10, min_mapq)
        inside, up, down = step_ratios(cov, start, end, pad, edge)
        fcov = depth_profile(bam, chrom, region["flank_start"], region["flank_start"] + 4000,
                             min_mapq)
        fcov2 = depth_profile(bam, chrom, region["flank_end"] - 4000, region["flank_end"], min_mapq)
        flank = _med(list(fcov.values()) + list(fcov2.values()))
        n_junc, n_clip = junction_reads(bam, fa, chrom, start, end, region["junction_tol"],
                                        min_clip, min_match, min_mapq)

    ratio = inside / flank if flank > 0 else 0.0
    # LIKELY call, per-sample and null-free. Deliberately a screen, not a verdict: it seeds the
    # cohort null with likely NEGATIVES, and microdup_cohort.py requires this AND a null-based z.
    if flank < min_flank_depth:
        call, why = "unusable", f"flank depth {flank:.1f} < {min_flank_depth}"
    elif n_junc >= min_junction and up >= min_step and down >= min_step:
        call, why = "likely_dup", "junction reads and both steps"
    elif n_junc >= min_junction:
        call, why = "likely_dup", "junction reads"
    elif up >= min_step and down >= min_step:
        call, why = "ambiguous", "both steps but no junction read"
    elif up >= min_step or down >= min_step:
        call, why = "ambiguous", "one step only"
    else:
        call, why = "likely_neutral", "no step, no junction"
    return MicroDupResult(sample, region["name"], region["gene"], chrom, start, end,
                          end - start + 1, round(inside, 2), round(flank, 2), round(ratio, 4),
                          round(up, 3), round(down, 3), n_junc, n_clip, call, why)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--fasta", required=True, help="reference the BAM was aligned to")
    p.add_argument("--regions", required=True, help="assets/microdup_regions.onebased.tsv")
    p.add_argument("--out", required=True)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--pad", type=int, default=60,
                   help="keep the plateau window this far inside each edge; a depth step cannot be "
                        "sharper than a read span, so the edges are a ramp")
    p.add_argument("--edge", type=int, default=250, help="width of the outside comparison windows")
    p.add_argument("--min-clip", type=int, default=15)
    p.add_argument("--min-match", type=int, default=15,
                   help="clipped bases that must match the opposite edge to count as a junction")
    p.add_argument("--min-step", type=float, default=1.5)
    p.add_argument("--min-junction", type=int, default=2)
    p.add_argument("--min-flank-depth", type=float, default=5.0)
    a = p.parse_args(argv)

    regions = read_regions(a.regions)
    if not regions:
        print(f"microdup: no regions in {a.regions}", file=sys.stderr)
        return 1
    rows = [analyze(a.bam, a.fasta, a.sample, r, min_mapq=a.min_mapq, pad=a.pad, edge=a.edge,
                    min_clip=a.min_clip, min_match=a.min_match, min_step=a.min_step,
                    min_junction=a.min_junction, min_flank_depth=a.min_flank_depth)
            for r in regions]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(asdict(rows[0])), delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(asdict(r))
    for r in rows:
        print(f"microdup: {r.sample} {r.name}: ratio={r.ratio} up={r.step_up} down={r.step_down} "
              f"junction={r.n_junction}/{r.n_clipped_edge} -> {r.likely_call} ({r.reason})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
