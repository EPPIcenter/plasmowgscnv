"""Build core-genome and Delly-exclude BEDs from the region-classification file.

Input is the MalariaGEN ``regions-20130225.onebased.txt`` (1-based, inclusive) with columns
``chrom  start  end  class`` where class is one of Core / Centromere / SubtelomericRepeat /
SubtelomericHypervariable / InternalHypervariable.

Two outputs (BED is 0-based, half-open):

* ``core``    -- Core intervals only. Use to restrict coverage/het analysis to the
                 well-behaved genome.
* ``exclude`` -- everything that is NOT Core. Feed to ``delly -x`` so structural-variant
                 discovery skips subtelomeres, centromeres and hypervariable islands (a
                 major source of sWGA false positives).

Optionally restrict to a contig subset (the Pf-only contigs of a combined reference) with
``--contigs`` (comma-separated list or a file with one contig per line).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

CORE_CLASS = "Core"


def _load_contigs(spec: str | None) -> set[str] | None:
    if not spec:
        return None
    path = Path(spec)
    if path.exists():
        return {ln.split()[0] for ln in path.read_text().splitlines() if ln.strip()}
    return {c.strip() for c in spec.split(",") if c.strip()}


def build_bed(
    regions_fn: str | Path,
    mode: str,
    contigs: set[str] | None = None,
) -> list[tuple[str, int, int, str]]:
    """Return BED rows (chrom, start0, end, class) for the requested mode."""
    if mode not in ("core", "exclude"):
        raise ValueError(f"mode must be 'core' or 'exclude', got {mode!r}")
    rows: list[tuple[str, int, int, str]] = []
    with Path(regions_fn).open() as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                raise ValueError(f"{regions_fn}:{lineno}: expected 4 columns, got {len(parts)}")
            chrom, start, end, cls = parts[0], parts[1], parts[2], parts[3]
            if contigs is not None and chrom not in contigs:
                continue
            keep = (cls == CORE_CLASS) if mode == "core" else (cls != CORE_CLASS)
            if keep:
                rows.append((chrom, int(start) - 1, int(end), cls))  # 1-based incl -> BED
    return rows


def window_rows(
    rows: list[tuple[str, int, int, str]], window: int, min_tile: int
) -> list[tuple[str, int, int, str]]:
    """Tile each interval into fixed-size windows (dropping trailing tiles < min_tile)."""
    out: list[tuple[str, int, int, str]] = []
    for chrom, s, e, cls in rows:
        p = s
        while p < e:
            q = min(p + window, e)
            if q - p >= min_tile:
                out.append((chrom, p, q, cls))
            p = q
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--regions", required=True, help="region-classification file (1-based)")
    p.add_argument("--mode", required=True, choices=["core", "exclude"])
    p.add_argument(
        "--contigs",
        help="restrict to these contigs: comma-separated list or a file (one per line)",
    )
    p.add_argument("--window", type=int, help="tile output into fixed-size windows (bp)")
    p.add_argument("--min-tile", type=int, default=5000, help="drop trailing tiles smaller than this")
    p.add_argument("--out", help="output BED (default: stdout)")
    args = p.parse_args(argv)

    rows = build_bed(args.regions, args.mode, _load_contigs(args.contigs))
    if args.window:
        rows = window_rows(rows, args.window, args.min_tile)
    out = open(args.out, "w") if args.out else sys.stdout
    try:
        for chrom, s, e, cls in rows:
            out.write(f"{chrom}\t{s}\t{e}\t{cls}\n")
    finally:
        if args.out:
            out.close()
    print(f"exclude: wrote {len(rows)} '{args.mode}' intervals", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
