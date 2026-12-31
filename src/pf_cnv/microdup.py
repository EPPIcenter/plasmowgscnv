#!/usr/bin/env python
"""Per-sample caller for sub-kilobase tandem duplications.

A feature such as the ~437 bp GCH1 promoter duplication is smaller than one coverage window of the
other depth callers, which average it into its surroundings. Its single-copy depth can also differ
from the flank's (the GCH1 promoter is AT-rich and reads low), so a carrier's depth is not simply 2x
the flank. Features are listed in `assets/microdup_regions.onebased.tsv`.

Every measurement is made within one sample, so carrier prevalence in the cohort cannot affect it:

  1. `ratio`  -- median depth over the segment / median depth over the local flank. Because of the
     locus offset it is not 2.0 for a carrier; microdup_cohort.py interprets it against a cohort
     baseline.
  2. `step_up` / `step_down` -- depth just inside each edge over depth just outside it. A tandem unit
     rises at the left edge and falls at the right. Neighbouring windows share the locus-wide offset,
     so it cancels. Requiring both separates a segment from a general depth wobble.
  3. `n_junction` -- reads clipped at one edge whose clipped bases match the reference at the other
     edge. This is direct evidence of a head-to-tail structure. When it is the only signal it is
     judged as a fraction of `n_clipped_edge` (see `classify`).

A clip pileup alone is not evidence: repeat boundaries near the edges collect clipped reads in
carriers and non-carriers alike, so a junction read must also match in sequence.

The cohort stage (microdup_cohort.py) builds a null from the samples called likely neutral here,
within coverage clusters, and combines both signals into the final call.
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

from pf_cnv.coords import interval0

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

    Built from alignment blocks rather than pysam's pileup, so the cost scales with reads.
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

    `pad` keeps the windows clear of the edges: a depth step cannot be sharper than a read span, so
    each edge is a ramp about one read length wide.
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
    """(n_junction, n_clipped_at_edge) for a tandem head-to-tail unit.

    In a tandem duplication of [start, end] the copies are joined end -> start. A read running off
    the left edge has a head that comes from the sequence ending at `end`, and a read running off the
    right edge has a tail that continues from the sequence starting at `start`. Clipped bases must
    match the opposite edge to count as a junction.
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


def classify(flank: float, up: float, down: float, n_junc: int, n_clip: int, *,
             min_step: float = 1.5, min_junction: int = 2, min_junction_frac: float = 0.10,
             min_flank_depth: float = 5.0) -> tuple[str, str]:
    """(likely_call, reason) from one sample's own numbers.

    This is a screen, not a verdict: `likely_neutral` samples seed the cohort null, and
    microdup_cohort.py makes the final call.

    `min_junction_frac` applies only when the junction is the sole signal. A bare junction count is
    not scale-free, because the number of clipped reads at the edges varies widely between samples,
    and a larger amplicon that shares one breakpoint with this unit adds many of them. When both
    depth steps are present the structure is already corroborated and a low fraction is accepted.
    """
    if flank < min_flank_depth:
        return "unusable", f"flank depth {flank:.1f} < {min_flank_depth}"
    junc_ok = n_junc >= min_junction
    junc_frac = (n_junc / n_clip) if n_clip else 0.0
    steps_ok = up >= min_step and down >= min_step
    if junc_ok and steps_ok:
        return "likely_dup", "junction reads and both steps"
    if junc_ok and junc_frac >= min_junction_frac:
        return "likely_dup", "junction reads"
    if junc_ok:
        # Not `likely_neutral`: a possible carrier must stay out of the cohort null.
        return "ambiguous", f"junction reads below {min_junction_frac:.2f} of clipped reads"
    if steps_ok:
        return "ambiguous", "both steps but no junction read"
    if up >= min_step or down >= min_step:
        return "ambiguous", "one step only"
    return "likely_neutral", "no step, no junction"


def analyze(bam_fn: str, fasta_fn: str, sample: str, region: dict, *, min_mapq: int = 20,
            pad: int = 60, edge: int = 250, min_clip: int = 15, min_match: int = 15,
            min_step: float = 1.5, min_junction: int = 2, min_flank_depth: float = 5.0,
            min_junction_frac: float = 0.10) -> MicroDupResult:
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
    call, why = classify(flank, up, down, n_junc, n_clip, min_step=min_step,
                         min_junction=min_junction, min_junction_frac=min_junction_frac,
                         min_flank_depth=min_flank_depth)
    start0, end0 = interval0(start, end)          # the region is 1-based; the report is 0-based
    return MicroDupResult(sample, region["name"], region["gene"], chrom, start0, end0,
                          end0 - start0, round(inside, 2), round(flank, 2), round(ratio, 4),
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
                   help="keep the depth windows this many bp clear of each edge, where depth ramps "
                        "over about a read length")
    p.add_argument("--edge", type=int, default=250, help="width of the outside comparison windows")
    p.add_argument("--min-clip", type=int, default=15)
    p.add_argument("--min-match", type=int, default=15,
                   help="clipped bases that must match the opposite edge to count as a junction")
    p.add_argument("--min-step", type=float, default=1.5)
    p.add_argument("--min-junction", type=int, default=2)
    p.add_argument("--min-junction-frac", type=float, default=0.10,
                   help="when the junction is the only signal, require this fraction of the reads "
                        "clipped at the edges to match the opposite edge. Ignored when both depth "
                        "steps are present")
    p.add_argument("--min-flank-depth", type=float, default=5.0)
    a = p.parse_args(argv)

    regions = read_regions(a.regions)
    if not regions:
        print(f"microdup: no regions in {a.regions}", file=sys.stderr)
        return 1
    rows = [analyze(a.bam, a.fasta, a.sample, r, min_mapq=a.min_mapq, pad=a.pad, edge=a.edge,
                    min_clip=a.min_clip, min_match=a.min_match, min_step=a.min_step,
                    min_junction=a.min_junction, min_flank_depth=a.min_flank_depth,
                    min_junction_frac=a.min_junction_frac)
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
