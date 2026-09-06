"""Breakpoint read-pair evidence (faceaway + same-direction).

Generalised port of MalariaGEN's ``create_breakpoint_read_counts_file_20250128.py``. The
numeric behaviour is preserved exactly (window arithmetic, orientation predicates, the
``pos < mpos`` guard) so results match the reference, with three deliberate changes:

  1. Breakpoint columns are addressed by name, not positional ``.iloc[]``.
  2. ``--min-mapq`` is exposed (default 0, matching MalariaGEN's ``mapping_quality > 0``).
     Raising it to ~20 is what separated real junctions from the MAPQ~48 phi29 chimera in
     this project; kept configurable so the default reproduces MalariaGEN.
  3. An optional ``--mate-landing`` diagnostic histograms where the mates of the reads in the
     start window actually map. A real tandem junction sends them to a tight cluster just
     inside the second breakpoint; a chimera scatters them elsewhere. This is what caught the
     phantom 372 kb / 442 kb CRT "breakpoint".

Two evidence types:

* tandem (everted / faceaway): for an ``A---B`` tandem duplication, a read just right of the
  first breakpoint (reverse strand) pairs with a mate just left of the second breakpoint
  (forward strand), the pair pointing away from each other -> "faceaway".
* DTD (same-direction): a dup-triplication-inverted-dup has an inverted middle segment, so
  the diagnostic pairs map in the *same* direction (both forward or both reverse) rather than
  everted. CRT has no DTD breakpoints; MDR1 and GCH1 do.
"""

from __future__ import annotations
from pf_cnv.coords import interval0, pos0

import argparse
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam

from .breakpoints import read_dtd, read_tandem


@dataclass
class Evidence:
    kind: str  # "faceaway" | "dtd_first" | "dtd_second"
    breakpoint_id: str
    target_gene: str
    chrom: str
    start_region: tuple[int, int]
    end_region: tuple[int, int]
    n_evidence: int
    n_reads: int
    proportion: float


def calc_proportion_faceaway(
    samfile: pysam.AlignmentFile,
    chrom: str,
    start_region: tuple[int, int],
    end_region: tuple[int, int],
    min_mapq: int = 0,
) -> tuple[float, int, int]:
    """Everted-pair proportion in ``start_region`` whose mate lands in ``end_region``.

    ``start_region`` sits just right of the first breakpoint; ``end_region`` just left of the
    second. Predicate is MalariaGEN's exactly (with ``min_mapq`` parameterising the loose
    ``> 0`` guard).
    """
    num_faceaway = 0
    num_reads = 0
    for x in samfile.fetch(chrom, start_region[0], start_region[1]):
        num_reads += 1
        if (
            x.is_paired
            and x.is_reverse
            and (not x.mate_is_reverse)
            and x.mpos >= end_region[0]
            and x.mpos <= end_region[1]
            and x.mapping_quality > min_mapq
            and x.pos < x.mpos  # e.g. PfGCH1_promoter_dup_1 where the windows nearly touch
        ):
            num_faceaway += 1
    proportion = num_faceaway / num_reads if num_reads > 0 else float(np.nan)
    return proportion, num_faceaway, num_reads


def calc_proportion_same_direction(
    samfile: pysam.AlignmentFile,
    chrom: str,
    start_region: tuple[int, int],
    end_region: tuple[int, int],
    direction: str,  # "forward" | "reverse"
    min_mapq: int = 0,
) -> tuple[float, int, int]:
    """Same-direction-pair proportion (inversion signature) in ``start_region``.

    NB: MalariaGEN's same-direction counter did not apply a MAPQ guard; ``min_mapq`` defaults
    to 0 so the default reproduces that, while allowing it to be tightened.
    """
    num_same = 0
    num_reads = 0
    for x in samfile.fetch(chrom, start_region[0], start_region[1]):
        num_reads += 1
        if x.mapping_quality <= min_mapq:
            continue
        in_end = end_region[0] <= x.mpos <= end_region[1]
        if direction == "forward":
            if x.is_paired and (not x.is_reverse) and (not x.mate_is_reverse) and in_end:
                num_same += 1
        elif direction == "reverse":
            if x.is_paired and x.is_reverse and x.mate_is_reverse and in_end:
                num_same += 1
        else:
            raise ValueError(f"direction must be 'forward' or 'reverse', got {direction!r}")
    proportion = num_same / num_reads if num_reads > 0 else float(np.nan)
    return proportion, num_same, num_reads


def mate_landing(
    samfile: pysam.AlignmentFile,
    chrom: str,
    start_region: tuple[int, int],
    min_mapq: int = 0,
    bin_size: int = 1000,
) -> Counter:
    """Histogram where the mates of everted reads in ``start_region`` actually map.

    Keys are ``(mate_chrom, binned_mate_pos)``; values are counts. A real junction
    concentrates the mass in one bin near the second breakpoint; a chimera smears it.
    """
    hist: Counter = Counter()
    for x in samfile.fetch(chrom, start_region[0], start_region[1]):
        if (
            x.is_paired
            and x.is_reverse
            and (not x.mate_is_reverse)
            and x.mapping_quality > min_mapq
            and x.pos < x.mpos
            and x.mpos >= 0
        ):
            mate_chrom = (
                samfile.get_reference_name(x.next_reference_id)
                if x.next_reference_id >= 0
                else "*"
            )
            hist[(mate_chrom, (x.mpos // bin_size) * bin_size)] += 1
    return hist


def collect_evidence(
    bam_fn: str | Path,
    tandem_fn: str | Path | None,
    dtd_fn: str | Path | None,
    region_size: int = 600,
    region_offset: int = 100,
    min_mapq: int = 0,
) -> list[Evidence]:
    """Compute all breakpoint evidence rows for one BAM."""
    out: list[Evidence] = []
    with pysam.AlignmentFile(str(bam_fn), "rb") as samfile:
        if tandem_fn is not None:
            for rec in read_tandem(tandem_fn):
                if not rec.use:
                    continue
                start_region = (
                    rec["first_breakpoint_end"] - region_offset,
                    rec["first_breakpoint_end"] - region_offset + region_size,
                )
                end_region = (
                    rec["second_breakpoint_start"] - region_size,
                    rec["second_breakpoint_start"],
                )
                prop, n, tot = calc_proportion_faceaway(
                    samfile, rec["chrom"], start_region, end_region, min_mapq
                )
                out.append(
                    Evidence(
                        "faceaway",
                        str(rec["breakpoint_id"]),
                        str(rec.get("target_gene", "")),
                        rec["chrom"],
                        start_region,
                        end_region,
                        n,
                        tot,
                        prop,
                    )
                )
        if dtd_fn is not None:
            for rec in read_dtd(dtd_fn):
                if not rec.use:
                    continue
                bid = str(rec["breakpoint_id"])
                gene = str(rec.get("target_gene", ""))
                # "first" junction: reverse same-direction between bp1 and bp2
                s1 = (
                    rec["first_breakpoint_start"] - region_offset,
                    rec["first_breakpoint_start"] - region_offset + region_size,
                )
                e1 = (
                    rec["second_breakpoint_start"] - region_offset,
                    rec["second_breakpoint_start"] - region_offset + region_size,
                )
                p1, n1, t1 = calc_proportion_same_direction(
                    samfile, rec["chrom"], s1, e1, "reverse", min_mapq
                )
                out.append(
                    Evidence("dtd_first", bid, gene, rec["chrom"], s1, e1, n1, t1, p1)
                )
                # "second" junction: forward same-direction between bp3 and bp4
                s2 = (
                    rec["third_breakpoint_end"] - region_size + region_offset,
                    rec["third_breakpoint_end"] + region_offset,
                )
                e2 = (
                    rec["fourth_breakpoint_end"] - region_size + region_offset,
                    rec["fourth_breakpoint_end"] + region_offset,
                )
                p2, n2, t2 = calc_proportion_same_direction(
                    samfile, rec["chrom"], s2, e2, "forward", min_mapq
                )
                out.append(
                    Evidence("dtd_second", bid, gene, rec["chrom"], s2, e2, n2, t2, p2)
                )
    return out


_HEADER = [
    "sample",
    "kind",
    "breakpoint_id",
    "target_gene",
    "chrom",
    "start_region_start",
    "start_region_end",
    "end_region_start",
    "end_region_end",
    "n_evidence",
    "n_reads",
    "proportion",
]


def write_tsv(sample: str, evidence: list[Evidence], out_fn: str | Path) -> None:
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    with out_fn.open("w") as fo:
        fo.write("\t".join(_HEADER) + "\n")
        for e in evidence:
            prop = "" if e.proportion != e.proportion else f"{e.proportion:.6f}"  # nan-safe
            fo.write(
                "\t".join(
                    str(v)
                    for v in [
                        sample,
                        e.kind,
                        e.breakpoint_id,
                        e.target_gene,
                        e.chrom,
                        # regions derive from the 1-based breakpoint asset; the report is
                        # 0-based half-open like every other output (pf_cnv.coords).
                        *interval0(*e.start_region),
                        *interval0(*e.end_region),
                        e.n_evidence,
                        e.n_reads,
                        prop,
                    ]
                )
                + "\n"
            )


def write_mate_landing(
    sample: str,
    bam_fn: str | Path,
    tandem_fn: str | Path,
    out_fn: str | Path,
    region_size: int,
    region_offset: int,
    min_mapq: int,
    top_n: int = 5,
) -> None:
    """Per-breakpoint mate-landing histogram (top bins) for the faceaway diagnostic."""
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(bam_fn), "rb") as samfile, out_fn.open("w") as fo:
        fo.write(
            "\t".join(
                [
                    "sample",
                    "breakpoint_id",
                    "expected_mate_chrom",
                    "expected_mate_pos",
                    "observed_mate_chrom",
                    "observed_mate_bin",
                    "count",
                    "rank",
                ]
            )
            + "\n"
        )
        for rec in read_tandem(tandem_fn):
            if not rec.use:
                continue
            start_region = (
                rec["first_breakpoint_end"] - region_offset,
                rec["first_breakpoint_end"] - region_offset + region_size,
            )
            hist = mate_landing(samfile, rec["chrom"], start_region, min_mapq)
            expected_pos = pos0(rec["second_breakpoint_start"])   # asset is 1-based
            for rank, ((mchrom, mbin), count) in enumerate(hist.most_common(top_n), 1):
                fo.write(
                    "\t".join(
                        str(v)
                        for v in [
                            sample,
                            rec["breakpoint_id"],
                            rec["chrom"],
                            expected_pos,
                            mchrom,
                            mbin,
                            count,
                            rank,
                        ]
                    )
                    + "\n"
                )


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True, help="sample ID (first output column)")
    p.add_argument("--bam", required=True, help="input BAM (indexed)")
    p.add_argument("--tandem", help="tandem-duplication breakpoints TSV")
    p.add_argument("--dtd", help="DTD (dup-trpinv-dup) breakpoints TSV")
    p.add_argument("--region-size", type=int, default=600)
    p.add_argument("--region-offset", type=int, default=100)
    p.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        help="minimum MAPQ (default 0 == MalariaGEN's 'mapping_quality > 0'; "
        "~20 separates real junctions from phi29 chimeras)",
    )
    p.add_argument("--out", required=True, help="output TSV path")
    p.add_argument(
        "--mate-landing",
        help="optional path to write the per-breakpoint mate-landing diagnostic TSV",
    )
    args = p.parse_args(argv)

    if not args.tandem and not args.dtd:
        p.error("provide at least one of --tandem / --dtd")

    evidence = collect_evidence(
        args.bam,
        args.tandem,
        args.dtd,
        region_size=args.region_size,
        region_offset=args.region_offset,
        min_mapq=args.min_mapq,
    )
    write_tsv(args.sample, evidence, args.out)
    print(f"faceaway: wrote {len(evidence)} evidence rows to {args.out}", file=sys.stderr)

    if args.mate_landing and args.tandem:
        write_mate_landing(
            args.sample,
            args.bam,
            args.tandem,
            args.mate_landing,
            args.region_size,
            args.region_offset,
            args.min_mapq,
        )
        print(f"faceaway: wrote mate-landing diagnostic to {args.mate_landing}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
