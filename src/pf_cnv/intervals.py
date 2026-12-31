"""Build GATK gCNV auxiliary files from call_regions.onebased.tsv + the genome .fai.

Two outputs, generated at runtime so nothing is hardcoded (they correspond to MalariaGEN's
01_intervals_of_interest.interval_list and 03_contig_ploidy_priors.tsv):

* windows BED -- one merged interval per contig spanning gene-center +/- flank (default 250 kb
  -> 500 kb windows, like MalariaGEN). Big enough for gCNV to learn local coverage bias while
  staying focused on the drug-resistance loci (and off the human contigs). Clamped to contig
  bounds using the .fai.
* contig-ploidy priors TSV -- for every contig that has a window, haploid priors
  (PLOIDY_PRIOR_0=0.0, _1=0.98, _2=0.01, _3=0.01 by default).
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def load_fai(fai_fn: str | Path) -> dict[str, int]:
    lengths: dict[str, int] = {}
    with open(fai_fn) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])
    return lengths


def build_windows(
    call_regions_fn: str | Path,
    contig_lengths: dict[str, int],
    flank: int,
) -> list[tuple[str, int, int]]:
    """Merged BED windows (0-based half-open) = gene-center +/- flank, clamped, merged per contig."""
    raw: dict[str, list[tuple[int, int]]] = {}
    with open(call_regions_fn, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chrom = row["chrom"]
            center = (int(row["gene_start"]) + int(row["gene_end"])) // 2
            length = contig_lengths.get(chrom)
            if length is None:
                raise SystemExit(f"contig {chrom!r} from call_regions not found in .fai")
            start = max(0, center - flank)
            end = min(length, center + flank)
            raw.setdefault(chrom, []).append((start, end))

    windows: list[tuple[str, int, int]] = []
    for chrom in sorted(raw):
        intervals = sorted(raw[chrom])
        cur_s, cur_e = intervals[0]
        for s, e in intervals[1:]:
            if s <= cur_e:  # overlap -> merge
                cur_e = max(cur_e, e)
            else:
                windows.append((chrom, cur_s, cur_e))
                cur_s, cur_e = s, e
        windows.append((chrom, cur_s, cur_e))
    return windows


def build_ploidy_priors(
    contigs: list[str], p0: float, p1: float, p2: float, p3: float
) -> str:
    lines = ["CONTIG_NAME\tPLOIDY_PRIOR_0\tPLOIDY_PRIOR_1\tPLOIDY_PRIOR_2\tPLOIDY_PRIOR_3"]
    for c in contigs:
        lines.append(f"{c}\t{p0}\t{p1}\t{p2}\t{p3}")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--call-regions", required=True)
    p.add_argument("--fai", required=True, help="genome .fai")
    p.add_argument("--flank", type=int, default=250000)
    p.add_argument("--out-windows", required=True, help="output BED")
    p.add_argument("--out-priors", required=True, help="output contig-ploidy-priors TSV")
    p.add_argument("--prior-0", type=float, default=0.0)
    p.add_argument("--prior-1", type=float, default=0.98)
    p.add_argument("--prior-2", type=float, default=0.01)
    p.add_argument("--prior-3", type=float, default=0.01)
    args = p.parse_args(argv)

    lengths = load_fai(args.fai)
    windows = build_windows(args.call_regions, lengths, args.flank)

    with open(args.out_windows, "w") as fo:
        for chrom, s, e in windows:
            fo.write(f"{chrom}\t{s}\t{e}\n")

    contigs = sorted({c for c, _, _ in windows})
    Path(args.out_priors).write_text(
        build_ploidy_priors(contigs, args.prior_0, args.prior_1, args.prior_2, args.prior_3)
    )
    print(
        f"gcnv-aux: {len(windows)} window(s) over {len(contigs)} contig(s); priors for {contigs}",
        file=__import__("sys").stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
