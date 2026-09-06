"""Caller for the chr05/chr07 A-type rRNA NAHR rearrangement (05-/07++).

The A-type rRNA loci on chromosomes 5 and 7 undergo the same non-allelic homologous recombination
as the S-type loci on 11 and 13 -- chr05 loses its distal arm, chr07's is duplicated. This module is
the 05-/07++ counterpart of `delbreak.py`, and follows its rules: a call needs coverage AND a
mechanism, and a depleted window with no mechanism is UNCALLABLE rather than negative.

WHY THIS IS NOT JUST ANOTHER delbreak WINDOW. On chr11/13 both arms have fixed extent, so two
fixed windows suffice. Here only the chr05 side does:

  * chr05 deletion -- fixed. First base after the paralogy (1,296,226) to the core boundary
    1,321,390 (25 kb).
  * chr07 duplication -- VARIABLE. It starts at the rRNA locus (the one invariant edge) and runs a
    variable distance before the chromosome breaks and heals with TARE1. Scoring it with one wide
    window is actively harmful: the arm could in principle run to the core boundary at 1,381,600
    (291 kb), but measured breakpoints never do -- so a 291 kb window would average ~90%
    non-duplicated sequence and bury a real 2x. (Same lesson as covscan's footprints: padding a
    mean is strictly harmful.)

THE BREAKPOINTS ARE DISCRETE AND CATALOGUED, which is what makes the variable extent tractable.
Across 96 TARE1-typed samples every break falls in a 27.6 kb window, at six positions:

    tare1_start   n    duplicated span from the rRNA
    1,091,789    18    1.4 kb  -- CLASS A, no genes duplicated
    1,112,832     1    22 kb   \\
    1,114,298     3    24 kb    |
    1,116,355    59    26 kb    > CLASS B, duplicates PF3D7_0726100 / FIKK7.1 / PMS1
    1,118,221    11    28 kb    |  (all breaks land inside PF3D7_0726400)
    1,119,418     4    29 kb   /

So the extent search is over six candidates, not a free sweep -- far more robust, and it degrades
gracefully on sWGA where a free changepoint scan is noisiest. A free scan remains as the fallback
for a breakpoint not in the catalogue.

The step statistic has a property worth relying on: when the true break lies BEYOND every catalogued
position, each candidate's flank is still inside the duplication, so no candidate shows a step and
the catalogued search ABSTAINS rather than confidently returning the nearest wrong break. Ranking by
the inside ratio alone would have guessed.

ONLY ONE PATTERN IS CALLED: 05-/07++. The reciprocal product (05+/07-) is possible in principle but
has never been observed here, exactly as its S-type counterpart (chr11del/chr13dup) has been seen
once, in FCR3, and never since. It is noted, not hunted.

TARE1 CAPS A DUPLICATION, so TARE1 and depletion of the SAME segment are mutually exclusive. Reads
carrying TARE1 sit at the healed end of the duplicated segment; they cannot also mark its absence.
Finding both is therefore not evidence for either -- it is genuinely ambiguous, and is reported that
way rather than being resolved in favour of whichever line is louder.

VERIFIED AGAINST AN ASSEMBLY. PfKH02 (`.../genomes/pf/genomes/PfKH02.fasta`) carries this event and
its assembly settles the geometry:

    PfKH02_05:  3D7 chr05 37,148-1,296,711  ->  3D7 chr07 1,083,233-1,118,221  ->  TARE1
                (chr05 backbone)               (34.8 kb of chr07, ident 0.984)     (180 units
                                                                                    in 3 kb)
    PfKH02_07:  one block spanning 909,964-1,386,245 -- the source chr07 is INTACT.

So the duplicated segment is present twice (native chr07 + the chimera), its right edge is one of
the six catalogued TARE1 starts (1,118,221), and TARE1 abuts that edge directly -- the assembly's
chr07 sequence ends at 1,351,654 and its TARE1 run begins at ~1,351,651.

Grounded in the same body of work as delbreak.py (Hathaway, Kim et al. eLife 2024) plus the
chr05/chr07 rRNA analysis; see docs/METHODS.md.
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
# EVERY window here starts at the first base AFTER the rRNA paralogy, never on it: reads inside a
# paralogous span multimap between the two chromosomes, so including even its last base lets one
# chromosome's depth leak into the other's measurement. The paralogy has three published extents --
# exact (chr05 ...-1,296,187 / chr07 ...-1,090,345), dup_regions (chr05 ...-1,296,225 / chr07
# ...-1,090,383) and a +/-5 kb padded convenience version. These use the widest TRUE extent
# (dup_regions), not the padded one, which would throw away 5 kb of genuinely unique sequence.
# chr05 arm lost in the rearrangement: paralogy end -> core boundary.
CHR05_DEL_WINDOW = ("Pf3D7_05_v3", 1296226, 1321390)
# The invariant left edge of the chr07 duplication: the end of the chr05/chr07 A-type paralogy.
CHR07_ANCHOR = ("Pf3D7_07_v3", 1090384)
# Observed TARE1 healing positions = the candidate right edges. The duplication may instead run to
# the end of chr07 (the full ~291 kb arm), which the free scan covers; ~25 kb is by far the most
# common outcome (59 of 96 typed samples stop at 1,116,355).
CHR07_KNOWN_BREAKS = (1091789, 1112832, 1114298, 1116355, 1118221, 1119418)
# A duplication shorter than this cannot be measured against a 2 kb coverage bin, so such a
# candidate is not scored -- a healed break that close to the rRNA leaves nothing to see.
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
    chr07_del_ratio: float      # the same arm read as a DELETION -- the class-A (05-/07-) signal
    chr07_covered_frac: float
    chr07_dup_start: int
    chr07_dup_end: int          # the CHOSEN right edge (a catalogued break, or a scanned one)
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

    The left edge never moves, so this is a one-dimensional search over the catalogued right edges.

    The statistic is a LOCAL step across the candidate edge: mean depth over [b - flank, b] minus
    mean depth over [b, b + flank], in units of the baseline. It has to be local. Two earlier
    versions failed on the assembly-confirmed sample PfKH02, both for the same underlying reason:

      * ranking by the whole-window ratio PLATEAUS -- every window stopping at or before the true
        break reads ~2x, so all of them tie and the tie breaks to the shortest candidate;
      * differencing that whole-window ratio against a flank does not fix it, because the inside
        statistic is a MEDIAN over ~28 kb and cannot feel a 1.2 kb overrun. On PfKH02 that put the
        edge at 1,119,418 where the assembly says 1,118,221, and it did so identically at 2000,
        1000, 500 and 250 bp bins -- so it was never a resolution problem.

    Restricted to a short window either side of the candidate, the overrun is most of what is being
    measured, and the true edge wins.

    Candidates shorter than CHR07_MIN_DUP_SPAN are not scored: a 1.4 kb window is shorter than one
    coverage bin and its "ratio" would be noise.

    Falls back to a free scan (fixed left edge, increasing right edge) only when no catalogued break
    qualifies -- for a breakpoint outside the catalogue. It is deliberately the fallback: the
    catalogued set accounts for all 96 typed samples, and a free scan is noisiest on exactly the
    sWGA libraries where this call is hardest.
    """
    def score(b):
        """(local step across b, whole-window ratio, covered_frac) for candidate right edge b.

        The reported `ratio` stays the robust whole-window median (it survives sWGA dropout, which
        is what `ratio_from_bins` exists for); only the EDGE CHOICE uses the local means, where
        sensitivity matters more than robustness because the spans are short.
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

    Mirrors delbreak's contract: the chr05 depletion is NECESSARY but never SUFFICIENT, because the
    same zero arises from a real deletion, from sWGA subtelomere dropout, and from a core-filtered
    BAM. A positive mechanism -- the chr07 duplication, or TARE1 at the healing point -- is what
    makes it a call.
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
    # TARE1 caps a duplication, so TARE1 over a segment that reads DEPLETED is self-contradictory:
    # the same reads cannot mark both a healed duplication end and the segment's absence. Report the
    # contradiction rather than resolving it -- this is the one branch where more evidence makes the
    # answer less certain, not more.
    chr07_depleted = chr07_del_ratio is not None and chr07_del_ratio <= chr07_del_frac
    if chr07_depleted and tare1 >= 1:
        return (False, "", "ambiguous (chr07 segment depleted AND TARE1 present -- contradictory)",
                "")
    if chr07_depleted:
        # 05-/07- is not a pattern we call. It is also what subtelomeric dropout on a degraded
        # library looks like, and the reciprocal 05+/07- has never been observed (cf. chr11del/
        # chr13dup, seen once in FCR3). Uncallable.
        return (False, "", "indeterminate (chr07 segment depleted, not a called pattern)", "")
    if tare1 >= min_tare1_reads:
        # chr05 arm gone + TARE1, but nothing measurably duplicated. This is a REAL call: the break
        # healed so close to the rRNA that the duplicated segment is shorter than a coverage bin
        # (the 1,091,789 break leaves 1.4 kb). TARE1 is highly specific to telomere healing, so it
        # carries the mechanism on its own here.
        #
        # It was tempting to read these samples' chr07 as DEPLETED -- they measure ~0.75 -- but the
        # mixture model says otherwise. Across the four breakpoint groups, chr05 copy number implies
        # a carrier fraction f and chr07 should read 1 + f*(dup_span/window); the two near-clonal
        # groups fit to within 0.07, while both low-purity groups sit ~0.25 low. The 1,091,789
        # group's 0.75-against-1.03 is that same offset, not a deletion.
        return (True, "Chromosome 5/7 recombination (minimal duplication)", "called",
                f"Pf3D7_07_v3 healed near the rRNA, TARE1 cap ({tare1} reads); "
                f"duplicated segment too short to measure")
    if tare1 >= 1:
        # TARE1 present but under the calling bar. Distinguished from "no mechanism at all" on
        # purpose: these are the samples a future recalibration would move, and reporting them as
        # mechanism-free would hide that.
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
            # A BAM whose header lacks these contigs is a property of THAT SAMPLE's alignment
            # (a different reference build, a hard-filtered BAM), and it fails the same way every
            # time -- so raising here would kill an entire cohort run for one sample, and a retry
            # would only burn attempts. Report it as an explicit uncallable row instead: the
            # module already has that concept for a BAM whose subtelomere was stripped, and this
            # is the stronger form of the same thing. The row still reaches calls.tsv, so the
            # sample reads as "could not be assessed", never as a confident negative.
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
        # Baseline from a unique, retained window on the SAME chromosome as the deletion, so a
        # per-chromosome depth difference cannot masquerade as a deletion. Defaults to a
        # centromere-proximal span on chr05 well clear of both MDR1 and the rearrangement.
        bchrom = baseline_chrom or dchrom
        bstart = baseline_start or 600000
        bend = baseline_end or 700000
        baseline = binned_baseline(sf, bchrom, bstart, bend, bin_size)

        del_bins = _bin_means(sf, dchrom, dstart, dend, bin_size)
        del_ratio, del_cov = ratio_from_bins(del_bins, baseline, 0.0)
        # measured WITHOUT the amplified-bin guard: for a deletion the informative quantity is how
        # empty the window is, and conditioning on bins being non-empty would hide exactly that.
        whole = _median(del_bins) or 0.0
        del_ratio = (whole / baseline) if baseline > 0 else 0.0

        # the chr07 arm measured as a DELETION over the full breakpoint bracket -- the class-A
        # signal used to detect the contradictory TARE1-plus-depletion case
        c7_bins = _bin_means(sf, achrom, apos, max(CHR07_KNOWN_BREAKS), bin_size)
        chr07_del_ratio = ((_median(c7_bins) or 0.0) / baseline) if baseline > 0 else 0.0

        dup_end, dup_ratio, dup_cov, source = choose_extent(
            sf, achrom, apos, baseline, bin_size=bin_size,
            min_covered_frac=min_covered_frac, dup_frac=dup_frac, scan_to=scan_to)

        # TARE1 is looked for across the whole breakpoint window, not at the chosen edge: on a
        # class-A sample there IS no chosen edge, and that is the case TARE1 exists to catch.
        tare1 = count_tare1(sf, achrom, apos - tare1_flank,
                            max(CHR07_KNOWN_BREAKS) + tare1_flank, min_units=min_tare1)
        # Same provenance guard as delbreak: a core-filtered BAM has no reads over either arm, so
        # the zero is about the BAM, not the sample.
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
                   help="invariant left edge of the chr07 duplication (end of the A-type paralogy)")
    p.add_argument("--bin-size", type=int, default=2000)
    p.add_argument("--del-frac", type=float, default=0.10,
                   help="chr05 arm ratio at or below which the arm counts as lost. CALIBRATED on "
                        "2204 samples incl. 107 known carriers: 0.10 admits ALL 107 while dropping "
                        "29 non-carriers relative to 0.15 (80 -> 51), so the tightening is free.")
    p.add_argument("--dup-frac", type=float, default=1.5)
    p.add_argument("--min-covered-frac", type=float, default=0.5)
    p.add_argument("--min-tare1", type=int, default=2,
                   help="TARE1 repeat UNITS required within one read for it to count (not a read "
                        "count -- see --min-tare1-reads)")
    p.add_argument("--min-tare1-reads", type=int, default=3,
                   help="TARE1-carrying READS required to call the minimal-duplication case, where "
                        "nothing is measurably duplicated and TARE1 is the whole mechanism. 1 is far "
                        "too lenient: on 2204 samples 774 non-carriers have >=1 read. CALIBRATED at "
                        "3 -- the 19 known minimal-duplication carriers have 3,6,6,13,15,17,54..194, "
                        "so >=3 keeps ALL of them while dropping 7 of 21 unverified TARE1-only "
                        "candidates. Irrelevant to calls a measurable chr07 duplication carries.")
    p.add_argument("--scan-to", type=int, default=None,
                   help="right limit of the FALLBACK free scan (default: catalogued breaks only). "
                        "Set e.g. 1125415 (the end of PF3D7_0726400) to admit an uncatalogued "
                        "breakpoint; the catalogued set already accounts for all 96 typed samples.")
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
    # The catalogued chr07 geometry is 1-based inclusive (it is transcribed from the assembly);
    # the REPORT is 0-based half-open like every other output. Convert at write time so the
    # analysis keeps working in the space its constants are written in.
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
