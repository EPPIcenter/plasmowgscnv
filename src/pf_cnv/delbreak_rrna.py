"""Caller for the chr05/chr07 A-type rRNA NAHR rearrangement (05-/07++).

The A-type rRNA loci on chromosomes 5 and 7 undergo the same non-allelic homologous recombination as
the S-type loci on 11 and 13: chr05 loses its distal arm and chr07's is duplicated. This is the
05-/07++ counterpart of `delbreak.py` and follows the same rules: a call needs coverage and a
mechanism, and a depleted window with no mechanism is indeterminate rather than negative.

Geometry:

  * chr05 deletion -- fixed: from the first base after the paralogy (1,296,226) to the core boundary
    1,321,390.
  * chr07 duplication -- variable: it starts at the rRNA locus and runs until the chromosome breaks
    and heals with TARE1. One window over the whole arm would average in non-duplicated sequence and
    hide a real 2x, so the right edge is searched for.

Known chr07 breaks fall at six positions, so the search is over those candidates. A break at
1,091,789 leaves about 1.4 kb duplicated and no genes; the other five duplicate about 22-29 kb,
including PF3D7_0726100, FIKK7.1 and PMS1. If the true break lies beyond every known position, no
candidate shows a step in depth and the search returns nothing rather than the nearest wrong break.
`--scan-to` adds a free scan for such breaks.

Only 05-/07++ is called; the reciprocal product (05+/07-) is not. TARE1 marks the healed end of a
duplicated segment, so TARE1 together with depletion of the same segment is contradictory and is
reported as ambiguous.

Based on the approach of Hathaway, Kim et al. eLife 2024; see docs/METHODS.md.
"""

from __future__ import annotations

import argparse
import csv
import sys
from dataclasses import dataclass, asdict

import pysam

from pf_cnv.coords import interval0
from pf_cnv.delbreak import (
    _bin_means,
    _median,
    binned_baseline,
    count_tare1,
    mean_depth,
    ratio_from_bins,
)

__all__ = [
    "CHR05_DEL_WINDOW", "CHR07_ANCHOR", "CHR07_KNOWN_BREAKS", "CHR07_MIN_DUP_SPAN",
    "RrnaResult", "choose_extent", "classify", "analyze", "main",
]

# --- catalogued geometry (1-based inclusive, 3D7 v3) ------------------------------------------
# Every window starts at the first base after the rRNA paralogy: reads inside it multimap between the
# two chromosomes, so one chromosome's depth would leak into the other's measurement. The paralogy
# ends at chr05 1,296,225 and chr07 1,090,383.
# chr05 arm lost in the rearrangement: paralogy end -> core boundary.
CHR05_DEL_WINDOW = ("Pf3D7_05_v3", 1296226, 1321390)
# Fixed left edge of the chr07 duplication: the end of the chr05/chr07 A-type paralogy.
CHR07_ANCHOR = ("Pf3D7_07_v3", 1090384)
# Known TARE1 healing positions, used as candidate right edges.
CHR07_KNOWN_BREAKS = (1091789, 1112832, 1114298, 1116355, 1118221, 1119418)
# A shorter duplication cannot be measured with 2 kb coverage bins, so such a candidate is not
# scored.
CHR07_MIN_DUP_SPAN = 5000


@dataclass
class RrnaResult:
    sample: str
    gene: str
    rearrangement_present: bool
    rearrangement_type: str
    chr05_del_ratio: float
    chr05_covered_frac: float
    chr07_dup_ratio: float
    chr07_del_ratio: float      # depth ratio over the whole bracket of known breaks
    chr07_covered_frac: float
    chr07_dup_start: int
    chr07_dup_end: int          # the chosen right edge (a catalogued break, or a scanned one)
    chr07_extent_source: str    # "catalogued" | "scanned" | "none"
    tare1_reads: int
    subtelomere_covered: bool
    call_status: str
    breakpoint_region: str


def choose_extent(
    samfile,
    chrom: str,
    anchor: int,
    baseline: float,
    *,
    breaks=CHR07_KNOWN_BREAKS,
    bin_size: int = 2000,
    min_covered_frac: float = 0.5,
    dup_frac: float = 1.5,
    scan_to: int | None = None,
    scan_step: int = 2000,
    flank_bp: int = 6000,
) -> tuple[int, float, float, str]:
    """Pick the duplication's right edge. Returns (end, ratio, covered_frac, source).

    The left edge is fixed, so this is a one-dimensional search over the catalogued right edges.

    The statistic is a local step across the candidate edge: mean depth over [b - flank, b] minus
    mean depth over [b, b + flank], in units of the baseline. A whole-window ratio cannot rank the
    candidates: every window stopping at or before the true break reads about 2x, and its median
    hardly changes when the window overruns the break by a kilobase.

    Candidates no longer than CHR07_MIN_DUP_SPAN are not scored, because they span too few coverage
    bins. When no catalogued break qualifies and `scan_to` is set, the same statistic is evaluated on
    a regular grid up to `scan_to`.
    """
    def score(b):
        """(local step across b, whole-window ratio, covered_frac) for candidate right edge b.

        The reported `ratio` is the whole-window median from `ratio_from_bins`, which tolerates sWGA
        dropout. Only the edge choice uses the local means, where sensitivity matters more.
        """
        bins = _bin_means(samfile, chrom, anchor, b, bin_size)
        ratio, covered = ratio_from_bins(bins, baseline, min_covered_frac)
        if baseline <= 0:
            return 0.0, ratio, covered
        lo = max(anchor, b - flank_bp)
        inside = mean_depth(samfile, chrom, lo, b) / baseline
        outside = mean_depth(samfile, chrom, b, b + flank_bp) / baseline
        return inside - outside, ratio, covered

    best = (0, 0.0, 0.0, "none")
    best_step = 0.0
    for b in breaks:
        if b - anchor <= CHR07_MIN_DUP_SPAN:
            continue
        step, ratio, covered = score(b)
        if ratio >= dup_frac and step > best_step:
            best, best_step = (b, ratio, covered, "catalogued"), step
    if best[3] != "none" or scan_to is None:
        return best
    # fallback: the same statistic over a regular grid instead of the catalogue
    b = anchor + max(scan_step, CHR07_MIN_DUP_SPAN)
    while b <= scan_to:
        step, ratio, covered = score(b)
        if ratio >= dup_frac and step > best_step:
            best, best_step = (b, ratio, covered, "scanned"), step
        b += scan_step
    return best


def classify(
    del_ratio: float,
    dup_ratio: float,
    dup_end: int,
    tare1: int,
    *,
    anchor: int = CHR07_ANCHOR[1],
    del_frac: float = 0.10,
    dup_frac: float = 1.5,
    chr07_del_ratio: float | None = None,
    chr07_del_frac: float = 0.6,
    min_tare1_reads: int = 3,
    subtelomere_covered: bool = True,
) -> tuple[bool, str, str, str]:
    """(present, type, call_status, breakpoint_region) from the measured pieces.

    As in delbreak, chr05 depletion is necessary but not sufficient: a real deletion, sWGA
    subtelomere dropout and a core-filtered BAM all give a low ratio. A positive mechanism, either
    the chr07 duplication or TARE1 at the healing point, makes it a call.
    """
    if not subtelomere_covered:
        return (False, "", "uncallable (subtelomere not covered)",
                "chr05/chr07 arms absent from this BAM")
    depleted = del_ratio <= del_frac
    duplicated = dup_ratio >= dup_frac and dup_end > anchor
    if not depleted:
        return False, "", "called", ""
    if duplicated:
        cap = f", TARE1 cap ({tare1} reads)" if tare1 >= 1 else ", no TARE1 cap seen"
        return (True, "Chromosome 5/7 recombination", "called",
                f"Pf3D7_07_v3:{anchor}-{dup_end} duplicated{cap}")
    # TARE1 caps a duplication, so it cannot also mark a depleted segment. Report the contradiction
    # rather than resolving it.
    chr07_depleted = chr07_del_ratio is not None and chr07_del_ratio <= chr07_del_frac
    if chr07_depleted and tare1 >= 1:
        return (False, "", "ambiguous (chr07 segment depleted AND TARE1 present -- contradictory)",
                "")
    if chr07_depleted:
        # 05-/07- is not a called pattern, and it is also what subtelomeric dropout on a degraded
        # library looks like.
        return (False, "", "indeterminate (chr07 segment depleted, not a called pattern)", "")
    if tare1 >= min_tare1_reads:
        # The break healed so close to the rRNA that the duplicated segment is shorter than a
        # coverage bin. TARE1 is specific to telomere healing, so it carries the mechanism alone.
        return (True, "Chromosome 5/7 recombination (minimal duplication)", "called",
                f"Pf3D7_07_v3 healed near the rRNA, TARE1 cap ({tare1} reads); "
                f"duplicated segment too short to measure")
    if tare1 >= 1:
        # Reported separately from "no mechanism", because a lower read threshold would call it.
        return (False, "",
                f"indeterminate (chr05 depleted, TARE1 {tare1} read(s) below the "
                f"{min_tare1_reads}-read bar, no measurable chr07 dup)", "")
    return (False, "", "indeterminate (chr05 depleted, no chr07 mechanism)", "")


def analyze(
    bam: str,
    sample: str,
    *,
    del_window=CHR05_DEL_WINDOW,
    anchor=CHR07_ANCHOR,
    bin_size: int = 2000,
    del_frac: float = 0.10,
    dup_frac: float = 1.5,
    min_covered_frac: float = 0.5,
    min_tare1: int = 2,
    min_tare1_reads: int = 3,
    baseline_chrom: str | None = None,
    baseline_start: int = 0,
    baseline_end: int = 0,
    scan_to: int | None = None,
    tare1_flank: int = 5000,
) -> RrnaResult:
    dchrom, dstart, dend = del_window
    achrom, apos = anchor
    with pysam.AlignmentFile(bam, "rb") as sf:
        refs = set(sf.references)
        if dchrom not in refs or achrom not in refs:
            # These contigs are missing when the BAM was aligned to another reference or filtered.
            # Raising would stop the whole run for one sample, and a retry would fail the same way,
            # so return an explicit uncallable row instead.
            missing = ", ".join(sorted({dchrom, achrom} - refs))
            return RrnaResult(
                sample=sample, gene="chr05_chr07_rearrangement",
                rearrangement_present=False, rearrangement_type="",
                chr05_del_ratio=0.0, chr05_covered_frac=0.0,
                chr07_dup_ratio=0.0, chr07_del_ratio=0.0, chr07_covered_frac=0.0,
                chr07_dup_start=0, chr07_dup_end=0, chr07_extent_source="none",
                tare1_reads=0, subtelomere_covered=False,
                call_status="uncallable (contigs absent from BAM header)",
                breakpoint_region=f"{missing} not in this BAM's header",
            )
        # Baseline from an interior window on the same chromosome as the deletion, so a
        # per-chromosome depth difference cannot look like a deletion. The default window on chr05 is
        # clear of both MDR1 and the rearrangement.
        bchrom = baseline_chrom or dchrom
        bstart = baseline_start or 600000
        bend = baseline_end or 700000
        baseline = binned_baseline(sf, bchrom, bstart, bend, bin_size)

        del_bins = _bin_means(sf, dchrom, dstart, dend, bin_size)
        del_ratio, del_cov = ratio_from_bins(del_bins, baseline, 0.0)
        # Median over all bins: conditioning on covered bins, as ratio_from_bins does, would hide how
        # empty the window is.
        whole = _median(del_bins) or 0.0
        del_ratio = (whole / baseline) if baseline > 0 else 0.0

        # chr07 depth over the whole bracket of known breaks, used to detect TARE1 together with
        # depletion
        c7_bins = _bin_means(sf, achrom, apos, max(CHR07_KNOWN_BREAKS), bin_size)
        chr07_del_ratio = ((_median(c7_bins) or 0.0) / baseline) if baseline > 0 else 0.0

        dup_end, dup_ratio, dup_cov, source = choose_extent(
            sf, achrom, apos, baseline, bin_size=bin_size,
            min_covered_frac=min_covered_frac, dup_frac=dup_frac, scan_to=scan_to)

        # TARE1 is counted across the whole breakpoint window, because a minimal duplication has no
        # chosen edge.
        tare1 = count_tare1(sf, achrom, apos - tare1_flank,
                            max(CHR07_KNOWN_BREAKS) + tare1_flank, min_units=min_tare1)
        # A core-filtered BAM has no reads over the arm, so its zero depth says nothing about the
        # sample.
        subtelo = bool(del_bins) and any(b > 0 for b in del_bins)

    present, rtype, status, region = classify(
        del_ratio, dup_ratio, dup_end, tare1, anchor=apos,
        del_frac=del_frac, dup_frac=dup_frac, chr07_del_ratio=chr07_del_ratio,
        min_tare1_reads=min_tare1_reads, subtelomere_covered=subtelo)

    return RrnaResult(
        sample=sample, gene="chr05_chr07_rearrangement",
        rearrangement_present=present, rearrangement_type=rtype,
        chr05_del_ratio=round(del_ratio, 3), chr05_covered_frac=round(del_cov, 3),
        chr07_dup_ratio=round(dup_ratio, 3), chr07_del_ratio=round(chr07_del_ratio, 3),
        chr07_covered_frac=round(dup_cov, 3),
        chr07_dup_start=apos, chr07_dup_end=dup_end, chr07_extent_source=source,
        tare1_reads=tare1, subtelomere_covered=subtelo,
        call_status=status, breakpoint_region=region,
    )


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--chr05-del-window", default="Pf3D7_05_v3:1296226-1321390")
    p.add_argument("--chr07-anchor", default="Pf3D7_07_v3:1090384",
                   help="fixed left edge of the chr07 duplication (end of the A-type paralogy)")
    p.add_argument("--bin-size", type=int, default=2000)
    p.add_argument("--del-frac", type=float, default=0.10,
                   help="chr05 arm ratio at or below which the arm counts as lost (default 0.10)")
    p.add_argument("--dup-frac", type=float, default=1.5)
    p.add_argument("--min-covered-frac", type=float, default=0.5)
    p.add_argument("--min-tare1", type=int, default=2,
                   help="TARE1 repeat units required within one read for it to count (for the number "
                        "of reads, see --min-tare1-reads)")
    p.add_argument("--min-tare1-reads", type=int, default=3,
                   help="TARE1-carrying reads required to call the minimal-duplication case, where "
                        "TARE1 is the only mechanism (default 3; one or two reads are common "
                        "background). Not applied when a chr07 duplication is measurable")
    p.add_argument("--scan-to", type=int, default=None,
                   help="right limit of the fallback free scan (default: catalogued breaks only). "
                        "For example, 1125415 (the end of PF3D7_0726400) admits an uncatalogued "
                        "breakpoint up to there")
    args = p.parse_args(argv)

    def _region(s):
        c, rest = s.split(":")
        if "-" in rest:
            a, b = rest.split("-")
            return c, int(a), int(b)
        return c, int(rest)

    res = analyze(
        args.bam, args.sample,
        del_window=_region(args.chr05_del_window),
        anchor=_region(args.chr07_anchor),
        bin_size=args.bin_size, del_frac=args.del_frac, dup_frac=args.dup_frac,
        min_covered_frac=args.min_covered_frac, min_tare1=args.min_tare1,
        min_tare1_reads=args.min_tare1_reads,
        scan_to=args.scan_to,
    )
    row = asdict(res)
    # The chr07 constants are 1-based inclusive and the report is 0-based half-open, so convert here.
    if row.get("chr07_dup_start") and row.get("chr07_dup_end"):
        row["chr07_dup_start"], row["chr07_dup_end"] = interval0(
            row["chr07_dup_start"], row["chr07_dup_end"])
    with open(args.out, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(row), delimiter="\t")
        w.writeheader()
        w.writerow(row)
    print(f"delbreak_rrna {res.sample}: chr05 {res.chr05_del_ratio:.2f}x, "
          f"chr07 {res.chr07_dup_ratio:.2f}x over {res.chr07_dup_start}-{res.chr07_dup_end} "
          f"({res.chr07_extent_source}), TARE1 {res.tare1_reads} -> "
          f"{res.rearrangement_type or res.call_status}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
