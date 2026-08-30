"""Deletion breakpoint / pattern classifier for pfhrp2 and pfhrp3 (automates the manual step).

Implements the coverage-pattern + TARE1 logic of Hathaway, Kim et al. eLife 2024
(https://doi.org/10.7554/eLife.93534). A coverage-based deletion is only trusted with breakpoint
evidence; here the "breakpoint" is established from CLEAN signals on UNIQUE sequence, so the
15.2 kb chr11/chr13 paralogous rRNA duplication (where reads multimap and the junction can't be
pinned) is never searched for split reads.

pfhrp3 (chromosome 13) has three patterns:
  * 13-11++  -- chr13 deleted from the paralogy to the telomere, with the chr11 segment telomeric
                to the paralogy DUPLICATED (~2x). Detected as: chr13 unique 3' window ~0 AND chr11
                unique post-paralogy window ~2x. (Most common; Americas/Africa.)
  * 13-5++   -- chr13 deleted from ~2,835,587 (3' of the paralogy, unique) to the telomere, with a
                chr5 segment (incl. pfmdr1) DUPLICATED (~2x) + discordant chr13->chr5 mates + TARE1
                on the chr5 duplication. (Asia.)
  * 13-TARE1 -- simple breakage + telomere healing: TARE1 where chr13 coverage drops, no chr5/chr11.

pfhrp2 (chromosome 8) occurs ONLY by breakage + telomere healing (TARE1).

TARE1 (telomere-associated tandem repeat 1) = 7 bp TT[CT]AGGG, required >= 2 in tandem
(Vernick & McCutchan 1988).
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass

import pysam

# TARE1 is a DEGENERATE tandem repeat of the 7 bp unit TT[CT]AGGG (Vernick & McCutchan 1988) --
# the units are imperfect, so we count occurrences of the single unit rather than requiring a
# perfect {2,} tandem. >= min_units occurrences of the (rare, GGG-containing) unit in one read is
# a strong telomere signal in the AT-rich genome.
_TARE1 = re.compile(r"TT[CT]AGGG")
_TARE1_RC = re.compile(r"CCCT[AG]AA")  # reverse complement


def _parse_region(s: str) -> tuple[str, int, int]:
    chrom, coords = s.split(":")
    a, b = coords.split("-")
    return chrom, int(a), int(b)


def _median(vals):
    vals = sorted(vals)
    n = len(vals)
    return 0.0 if n == 0 else (vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2)


def mean_depth(samfile, chrom: str, start: int, end: int) -> float:
    cov = samfile.count_coverage(chrom, start, end)
    n = end - start
    if n <= 0:
        return 0.0
    return sum(cov[b][i] for b in range(4) for i in range(n)) / n


def _bin_means(samfile, chrom: str, start: int, end: int, bin_size: int = 2000) -> list[float]:
    cov = samfile.count_coverage(chrom, start, end)
    n = end - start
    depth = [cov[0][i] + cov[1][i] + cov[2][i] + cov[3][i] for i in range(n)]
    return [sum(depth[b:b + bin_size]) / bin_size for b in range(0, max(1, n - bin_size), bin_size)]


def binned_baseline(samfile, chrom: str, start: int, end: int, bin_size: int = 2000) -> float:
    """Median of per-bin mean depth over a unique, retained (centromeric) window."""
    return _median(_bin_means(samfile, chrom, start, end, bin_size)) or 0.0


def amplified_ratio(samfile, chrom: str, start: int, end: int, baseline: float,
                    bin_size: int = 2000, min_covered_frac: float = 0.5) -> tuple[float, float]:
    """Duplication ratio over the AMPLIFIED bins (>= 0.25x baseline), plus the fraction of bins
    that qualified. Returns (ratio, covered_frac).

    Ignoring dropout bins keeps sWGA dropout inside a genuinely duplicated window from dragging a
    real 2x to zero. But conditioning on bins being high and then reporting how high they are is
    only meaningful while most of the window is still covered: with 90% of a window dropped out,
    the median of the survivors describes the survivors, not the window. In the 602-sample global
    cohort this called "Chromosome 11 recombination" on 14 samples whose chr11 window was at 0.38x
    measured whole -- all of them samples that had lost coverage at EVERY chromosome end, so their
    hrp3 "deletion" and their chr11 "duplication" were one artifact. `min_covered_frac` is the
    guard: below it the window is too gappy to score and the ratio is reported as 0.

    Validated on lab strains: the four true hrp3 deletions (PfHB3, HB3-02, HB3-UCSF, PfSD01) all
    have well-covered chr11 windows and pass; the 14 do not.
    """
    if baseline <= 0:
        return 0.0, 0.0
    bins = _bin_means(samfile, chrom, start, end, bin_size)
    return ratio_from_bins(bins, baseline, min_covered_frac)


def ratio_from_bins(bins: list[float], baseline: float,
                    min_covered_frac: float = 0.5) -> tuple[float, float]:
    """Pure core of `amplified_ratio` -- see there for why the coverage guard exists."""
    if baseline <= 0 or not bins:
        return 0.0, 0.0
    amplified = [b for b in bins if b >= 0.25 * baseline]
    covered = len(amplified) / len(bins)
    if covered < min_covered_frac:
        return 0.0, covered
    return (_median(amplified) / baseline), covered


def count_tare1(samfile, chrom: str, start: int, end: int, min_units: int = 2, min_mapq: int = 0) -> int:
    """Reads over [start,end] whose sequence (incl. soft-clips) carries >= min_units TARE1 units
    (degenerate TT[CT]AGGG repeat), on either strand."""
    n = 0
    for read in samfile.fetch(chrom, max(0, start), end):
        if read.is_unmapped:
            continue
        seq = read.query_sequence or ""
        if len(_TARE1.findall(seq)) >= min_units or len(_TARE1_RC.findall(seq)) >= min_units:
            n += 1
    return n


def count_discordant_to(samfile, chrom: str, start: int, end: int, partner: str, min_mapq: int = 20) -> int:
    """Read pairs in [start,end] whose mate maps to `partner` chromosome (e.g. chr5 for 13-5++)."""
    ref_name = {i: nm for i, nm in enumerate(samfile.references)}
    n = 0
    for read in samfile.fetch(chrom, max(0, start), end):
        if read.is_unmapped or read.mapping_quality < min_mapq or not read.is_paired:
            continue
        if read.mate_is_unmapped or read.next_reference_id < 0:
            continue
        if ref_name.get(read.next_reference_id) == partner:
            n += 1
    return n


@dataclass
class DelResult:
    sample: str
    gene: str
    deletion_present: bool
    deletion_type: str
    chr13_del_ratio: float
    chr11_dup_ratio: float
    chr5_dup_ratio: float
    chr11_covered_frac: float   # fraction of chr11-window bins above 0.25x baseline
    chr5_covered_frac: float
    n_discordant_chr5: int
    tare1_reads: int
    subtelomere_covered: bool   # False => region stripped (core-filtered BAM) -> uncallable
    call_status: str            # deletion | no_deletion | indeterminate_* (see analyze)
    breakpoint_region: str


def analyze(
    bam_fn: str,
    sample: str,
    gene: str,
    gene_chrom: str,
    gene_start: int,
    gene_end: int,
    *,
    is_del_gene: bool,
    hrp3_del_window: tuple[str, int, int],
    hrp2_del_window: tuple[str, int, int],
    chr11_dup_window: tuple[str, int, int],
    chr5_dup_window: tuple[str, int, int],
    paralog_chr13: tuple[str, int, int],
    chr5_partner: str,
    del_frac: float = 0.15,
    dup_frac: float = 1.5,
    is_swga: bool = False,
    dup_frac_swga: float = 1.15,
    min_discordant: int = 3,
    min_tare1: int = 2,
    baseline_offset_far: int = 500000,
    baseline_offset_near: int = 300000,
    min_covered_frac: float = 0.5,
) -> DelResult:
    empty = DelResult(sample, gene, False, "", 0, 0, 0, 0, 0, 0, 0, True, "no_deletion", "")
    if not is_del_gene:
        return empty

    with pysam.AlignmentFile(bam_fn, "rb") as sf:
        # is the subtelomere present at all? (core-genome-filtered BAMs strip it, so the region is
        # absent for EVERY sample and hrp deletion can't be assessed -- flag it explicitly)
        sub_lo, sub_hi = (2810000, 2842000) if gene.lower() == "hrp3" else (gene_start, gene_end + 40000)
        try:
            subtelo_reads = sf.count(gene_chrom, sub_lo, sub_hi)
        except ValueError:
            subtelo_reads = 0
        subtelo_covered = subtelo_reads > 0
        # baseline: unique, centromeric (retained) window of the gene's chromosome
        b_lo = max(0, gene_start - baseline_offset_far)
        b_hi = max(b_lo + 1, gene_start - baseline_offset_near)
        baseline = binned_baseline(sf, gene_chrom, b_lo, b_hi)
        if baseline <= 0:
            return DelResult(sample, gene, False, "", 0, 0, 0, 0, 0, 0, 0, subtelo_covered,
                             "indeterminate_no_baseline", "")

        # sWGA attenuates a 2x gain toward the noise floor (matched pairs: chr11 1.737 -> 0.82),
        # so an absolute dup threshold set on WGS cannot fire. Only applied when a prep label is
        # actually supplied -- unlabelled samples keep the WGS threshold rather than being guessed at.
        dup_thr = dup_frac_swga if is_swga else dup_frac
        is_hrp3 = gene.lower() == "hrp3"
        del_win = hrp3_del_window if is_hrp3 else hrp2_del_window
        del_ratio = mean_depth(sf, *del_win) / baseline
        # Gene-window depletion is NECESSARY but NOT SUFFICIENT: the same ~0 arises from a real
        # deletion, sWGA subtelomere dropout, OR a core-genome-filtered BAM (the region is stripped
        # for every sample). So the call is driven by a POSITIVE mechanism signal (chr11 dup / chr5
        # junction / TARE1); a depleted window with no mechanism is uncallable, not a deletion.
        depleted = del_ratio < del_frac

        chr11_dup = chr5_dup = 0.0
        chr11_cov = chr5_cov = 0.0
        n_disc5 = tare1 = 0
        deletion_type = ""
        bp = ""

        if is_hrp3:
            chr11_dup, chr11_cov = amplified_ratio(sf, *chr11_dup_window, baseline,
                                                   min_covered_frac=min_covered_frac)
            chr5_dup, chr5_cov = amplified_ratio(sf, *chr5_dup_window, baseline,
                                                 min_covered_frac=min_covered_frac)
            n_disc5 = count_discordant_to(sf, gene_chrom, 2833000, 2842000, chr5_partner)
            tare1 = count_tare1(sf, gene_chrom, gene_start - 20000, gene_end + 5000, min_units=min_tare1)
            if chr5_dup >= dup_thr and n_disc5 >= min_discordant:  # chr5 needs the junction reads
                deletion_type, bp = "Chromosome 5 recombination", f"{gene_chrom}:2835587 -> {chr5_partner}:979203"
            elif chr11_dup >= dup_thr:
                deletion_type = "Chromosome 11 recombination"
                bp = f"within paralog {paralog_chr13[0]}:{paralog_chr13[1]}-{paralog_chr13[2]}"
            elif depleted and tare1 >= 1:
                deletion_type, bp = "Telomere healing", f"{gene_chrom} (TARE1 at coverage drop)"
        else:  # hrp2 -- telomere healing only
            tare1 = count_tare1(sf, gene_chrom, gene_start - 15000, gene_end + 5000, min_units=min_tare1)
            if depleted and tare1 >= 1:
                deletion_type, bp = "Telomere healing", f"{gene_chrom} (TARE1 at coverage drop)"

        # all patterns require the gene window depleted (guards the reciprocal 11-13 hybrid)
        confirmed = {"Chromosome 11 recombination", "Chromosome 5 recombination", "Telomere healing"}
        present = deletion_type in confirmed and depleted

        # A depleted window with no mechanism is NOT a negative. sWGA preserves the depletion but
        # destroys both mechanism signals -- on matched lab-strain pairs the chr11 ratio fell 1.74
        # -> 0.82 (HB3) and TARE1 reads 163 -> 0 (D10), turning two known deletions into confident
        # negatives. Reporting that as `no_deletion` hides a false negative behind a real call, so
        # it gets its own status for integrate to treat as uncallable.
        if not subtelo_covered:
            call_status = "indeterminate_no_subtelomere"
        elif present:
            call_status = "deletion"
        elif depleted:
            call_status = "indeterminate_no_mechanism"
        else:
            call_status = "no_deletion"
        return DelResult(sample, gene, present, deletion_type if present else "", round(del_ratio, 3),
                         round(chr11_dup, 3), round(chr5_dup, 3), round(chr11_cov, 3),
                         round(chr5_cov, 3), n_disc5, tare1, subtelo_covered, call_status,
                         bp if present else "")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--call-regions", required=True)
    # coordinate windows (0-based, 3D7 v3 defaults from Hathaway 2024)
    p.add_argument("--hrp3-del-window", default="Pf3D7_13_v3:2841776-2844785")
    p.add_argument("--hrp2-del-window", default="Pf3D7_08_v3:1375557-1387982")
    p.add_argument("--chr11-dup-window", default="Pf3D7_11_v3:1933379-2003328")
    p.add_argument("--chr5-dup-window", default="Pf3D7_05_v3:952668-979203")
    p.add_argument("--paralog-chr13", default="Pf3D7_13_v3:2792023-2807386")
    p.add_argument("--chr5-partner", default="Pf3D7_05_v3")
    p.add_argument("--del-frac", type=float, default=0.15)
    p.add_argument("--dup-frac", type=float, default=1.5)
    p.add_argument("--min-covered-frac", type=float, default=0.5,
                   help="fraction of a dup window's bins that must clear 0.25x baseline before "
                        "its ratio is trusted; below this the window is too gappy to score")
    p.add_argument("--baseline-offset-far", type=int, default=500000,
                   help="baseline window = gene_start - far .. gene_start - near. Must be "
                        "genuinely interior: the old 150k/70k defaults still sat subtelomeric "
                        "for hrp3 and were themselves depressed in telomere-poor samples, "
                        "shrinking the ratio's denominator exactly where it inflates the call")
    p.add_argument("--baseline-offset-near", type=int, default=300000)
    p.add_argument("--prep-manifest",
                   help="OPTIONAL TSV sample<TAB>prep. When a sample's prep matches "
                        "--swga-prep-pattern its chr11/chr5 duplication threshold is relaxed to "
                        "--dup-frac-swga. Never required: without it every sample keeps the WGS "
                        "threshold, which is the conservative direction (missed calls, not false ones).")
    p.add_argument("--swga-prep-pattern", default="swga",
                   help="case-insensitive substring marking an sWGA prep in --prep-manifest")
    p.add_argument("--dup-frac-swga", type=float, default=1.15,
                   help="relaxed duplication threshold for sWGA samples (see --prep-manifest)")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    is_swga = False
    if args.prep_manifest:
        pat = args.swga_prep_pattern.lower()
        with open(args.prep_manifest, newline="") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2 and f[0] == args.sample:
                    is_swga = pat in f[1].lower()
                    break
        print(f"delbreak: {args.sample} prep label -> "
              f"{'sWGA (relaxed dup threshold)' if is_swga else 'not sWGA'}", file=sys.stderr)

    del_genes = {}
    with open(args.call_regions, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["gene"].lower().startswith("hrp"):
                del_genes[r["gene"]] = (r["chrom"], int(r["gene_start"]), int(r["gene_end"]))

    cols = ["sample", "gene", "deletion_present", "deletion_type", "chr13_del_ratio",
            "chr11_dup_ratio", "chr5_dup_ratio", "chr11_covered_frac", "chr5_covered_frac",
            "n_discordant_chr5", "tare1_reads",
            "subtelomere_covered", "call_status", "breakpoint_region"]
    with open(args.out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for gene, (chrom, gs, ge) in del_genes.items():
            r = analyze(
                args.bam, args.sample, gene, chrom, gs, ge, is_del_gene=True,
                hrp3_del_window=_parse_region(args.hrp3_del_window),
                hrp2_del_window=_parse_region(args.hrp2_del_window),
                chr11_dup_window=_parse_region(args.chr11_dup_window),
                chr5_dup_window=_parse_region(args.chr5_dup_window),
                paralog_chr13=_parse_region(args.paralog_chr13),
                chr5_partner=args.chr5_partner, del_frac=args.del_frac, dup_frac=args.dup_frac,
                min_covered_frac=args.min_covered_frac,
                is_swga=is_swga, dup_frac_swga=args.dup_frac_swga,
                baseline_offset_far=args.baseline_offset_far,
                baseline_offset_near=args.baseline_offset_near,
            )
            fo.write("\t".join(str(getattr(r, c)) for c in cols) + "\n")
    print(f"delbreak: {args.sample} classified {len(del_genes)} hrp loci -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
