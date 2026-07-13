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


def binned_baseline(samfile, chrom: str, start: int, end: int, bin_size: int = 2000) -> float:
    """Median of per-bin mean depth over a unique, retained (centromeric) window."""
    cov = samfile.count_coverage(chrom, start, end)
    n = end - start
    depth = [cov[0][i] + cov[1][i] + cov[2][i] + cov[3][i] for i in range(n)]
    means = [sum(depth[b:b + bin_size]) / bin_size for b in range(0, n - bin_size, bin_size)]
    return _median(means) or 0.0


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
    n_discordant_chr5: int
    tare1_reads: int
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
    min_discordant: int = 3,
    min_tare1: int = 2,
    baseline_offset_far: int = 150000,
    baseline_offset_near: int = 70000,
) -> DelResult:
    empty = DelResult(sample, gene, False, "", 0, 0, 0, 0, 0, "")
    if not is_del_gene:
        return empty

    with pysam.AlignmentFile(bam_fn, "rb") as sf:
        # baseline: unique, centromeric (retained) window of the gene's chromosome
        b_lo = max(0, gene_start - baseline_offset_far)
        b_hi = max(b_lo + 1, gene_start - baseline_offset_near)
        baseline = binned_baseline(sf, gene_chrom, b_lo, b_hi)
        if baseline <= 0:
            return empty

        is_hrp3 = gene.lower() == "hrp3"
        del_win = hrp3_del_window if is_hrp3 else hrp2_del_window
        del_ratio = mean_depth(sf, *del_win) / baseline
        deleted = del_ratio < del_frac
        if not deleted:
            return DelResult(sample, gene, False, "", round(del_ratio, 3), 0, 0, 0, 0, "")

        chr11_dup = chr5_dup = 0.0
        n_disc5 = tare1 = 0
        deletion_type = ""
        bp = ""

        if is_hrp3:
            chr11_dup = mean_depth(sf, *chr11_dup_window) / baseline
            chr5_dup = mean_depth(sf, *chr5_dup_window) / baseline
            # discordant chr13 -> chr5 near the 13-5++ junction (unique, 3' of paralogy)
            n_disc5 = count_discordant_to(sf, gene_chrom, 2833000, 2842000, chr5_partner)
            tare1 = count_tare1(sf, gene_chrom, gene_start - 20000, gene_end + 5000)
            if chr5_dup >= dup_frac or n_disc5 >= min_discordant:
                deletion_type, bp = "Chromosome 5 recombination", f"{gene_chrom}:2835587 -> {chr5_partner}:979203"
            elif chr11_dup >= dup_frac:
                deletion_type = "Chromosome 11 recombination"
                bp = f"within paralog {paralog_chr13[0]}:{paralog_chr13[1]}-{paralog_chr13[2]}"
            elif tare1 >= min_tare1:
                deletion_type, bp = "Telomere healing", f"{gene_chrom} (TARE1 at coverage drop)"
            else:
                deletion_type, bp = "Deletion (mechanism undetermined)", ""
        else:  # hrp2 -- telomere healing only
            tare1 = count_tare1(sf, gene_chrom, gene_start - 15000, gene_end + 5000)
            deletion_type = "Telomere healing" if tare1 >= min_tare1 else "Deletion (TARE1 not detected; sWGA?)"
            bp = f"{gene_chrom} (TARE1 at coverage drop)" if tare1 >= min_tare1 else ""

        return DelResult(sample, gene, True, deletion_type, round(del_ratio, 3),
                         round(chr11_dup, 3), round(chr5_dup, 3), n_disc5, tare1, bp)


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
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    del_genes = {}
    with open(args.call_regions, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["gene"].lower().startswith("hrp"):
                del_genes[r["gene"]] = (r["chrom"], int(r["gene_start"]), int(r["gene_end"]))

    cols = ["sample", "gene", "deletion_present", "deletion_type", "chr13_del_ratio",
            "chr11_dup_ratio", "chr5_dup_ratio", "n_discordant_chr5", "tare1_reads", "breakpoint_region"]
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
            )
            fo.write("\t".join(str(getattr(r, c)) for c in cols) + "\n")
    print(f"delbreak: {args.sample} classified {len(del_genes)} hrp loci -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
