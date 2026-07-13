"""Naive coverage-ratio CNV test -- a transparent complement to GATK gCNV.

Over each gene's window, tile overlapping windows (default 10 kb wide, 5 kb step) and take
mosdepth mean depth, then a two-step normalisation:

  1. per sample: divide each window by the sample's median depth on that window's CHROMOSOME
     (from broad "__core__" windows) -> removes per-sample depth and per-chromosome effects;
  2. per window: divide the sample-normalised value by the median across samples in the same
     CLUSTER/cohort -> a copy-ratio-like value (~1 normal, ~2 duplication, ~0.5 deletion).

Caveat (as intended): step 2's cross-sample median breaks when a CNV is common in the cohort
(> ~50% carriers) -- the copy-ratio scale is then off, but a coverage *pattern* (a block that
deviates from flanks) is still visible, and samples can be clustered on these profiles to find
groups with a shared coverage change. Treat this as corroborating evidence, not a caller.

Two subcommands:
  * ``windows``  -- build the combined tiled BED (gene tiles named by gene + "__core__" tiles);
  * ``profile``  -- read per-sample mosdepth over that BED + a cohort manifest -> ratios.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path
from statistics import median

CORE_NAME = "__core__"


# --------------------------------------------------------------------------- windows
def _load_fai(fai_fn: str | Path) -> dict[str, int]:
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai_fn)}


def build_windows(
    call_regions_fn: str | Path,
    fai_fn: str | Path,
    flank: int,
    tile: int,
    step: int,
    core_bed_fn: str | Path | None,
) -> list[tuple[str, int, int, str]]:
    """Tile a broad window per gene (gene centre +/- flank, default 500 kb) named by gene, plus
    optional core tiles (named __core__). The broad window (not just the known call region) lets
    a sustained run of elevated windows reveal NOVEL events that extend beyond the curated locus;
    concordance with the het block / gCNV (integrate) separates real blocks from sWGA noise."""
    lengths = _load_fai(fai_fn)
    rows: list[tuple[str, int, int, str]] = []
    with open(call_regions_fn, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            chrom = r["chrom"]
            centre = (int(r["gene_start"]) + int(r["gene_end"])) // 2
            lo = max(0, centre - flank)
            hi = min(lengths[chrom], centre + flank)
            p = lo
            while p < hi:
                q = min(p + tile, hi)
                if q - p >= tile // 2:
                    rows.append((chrom, p, q, r["gene"]))
                p += step
    if core_bed_fn:
        for line in open(core_bed_fn):
            f = line.split("\t")
            if len(f) >= 3:
                rows.append((f[0], int(f[1]), int(f[2]), CORE_NAME))
    return rows


# --------------------------------------------------------------------------- profile
def _open(fn):
    fn = str(fn)
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)


def _sid(fn) -> str:
    n = Path(fn).name
    for suf in (".regions.bed.gz", ".regions.bed"):
        if n.endswith(suf):
            return n[: -len(suf)]
    return Path(fn).stem


def read_regions_named(fn):
    """mosdepth regions.bed(.gz): chrom start end name depth -> list of (chrom,start,end,name,depth)."""
    out = []
    with _open(fn) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            out.append((f[0], int(f[1]), int(f[2]), f[3], float(f[4])))
    return out


def load_manifest(fn: str | Path | None) -> dict[str, str]:
    m: dict[str, str] = {}
    if not fn:
        return m
    with open(fn, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            m[r["sample"]] = r["cohort"]
    return m


def profile(region_files, manifest_fn):
    """Return list of dict rows: sample, cohort, gene, chrom, start, end, sample_norm, ratio."""
    manifest = load_manifest(manifest_fn)
    # per sample: chromosome median (from __core__), and gene-tile depths
    sample_chrom_med: dict[str, dict[str, float]] = {}
    sample_gene: dict[str, list] = {}
    for fn in region_files:
        s = _sid(fn)
        core_by_chrom: dict[str, list[float]] = {}
        gene_rows = []
        for chrom, st, en, name, dp in read_regions_named(fn):
            if name == CORE_NAME:
                core_by_chrom.setdefault(chrom, []).append(dp)
            else:
                gene_rows.append((chrom, st, en, name, dp))
        sample_chrom_med[s] = {c: median(v) for c, v in core_by_chrom.items() if v}
        sample_gene[s] = gene_rows

    samples = sorted(sample_gene)
    # step 1: per-sample chromosome-median normalisation
    norm: dict[str, dict[tuple, float]] = {}
    win_meta: dict[tuple, tuple] = {}
    for s in samples:
        norm[s] = {}
        for chrom, st, en, gene, dp in sample_gene[s]:
            med = sample_chrom_med.get(s, {}).get(chrom)
            key = (chrom, st, en)
            win_meta[key] = (gene, chrom, st, en)
            if med and med > 0:
                norm[s][key] = dp / med

    # step 2: per-window median across samples IN THE SAME CLUSTER
    def cohort_of(s):
        return manifest.get(s, "all")

    clusters = sorted({cohort_of(s) for s in samples})
    cluster_members = {c: [s for s in samples if cohort_of(s) == c] for c in clusters}

    rows = []
    for key, (gene, chrom, st, en) in sorted(win_meta.items()):
        for c in clusters:
            vals = [norm[s][key] for s in cluster_members[c] if key in norm[s]]
            if not vals:
                continue
            cmed = median(vals)
            for s in cluster_members[c]:
                if key not in norm[s]:
                    continue
                ratio = norm[s][key] / cmed if cmed > 0 else float("nan")
                rows.append(dict(sample=s, cohort=c, gene=gene, chrom=chrom,
                                 start=st, end=en, sample_norm=norm[s][key], ratio=ratio))
    return rows


def _longest_block(tiles, predicate):
    """Longest run of consecutive tiles (sorted by start) satisfying predicate(ratio).
    tiles: list of (start, end, ratio). Returns (start, end, n, median_ratio) or None."""
    best = None
    cur = []
    for st, en, ratio in tiles:
        if ratio == ratio and predicate(ratio):
            cur.append((st, en, ratio))
        else:
            if cur and (best is None or len(cur) > best[2]):
                best = (cur[0][0], cur[-1][1], len(cur), median(r for _, _, r in cur))
            cur = []
    if cur and (best is None or len(cur) > best[2]):
        best = (cur[0][0], cur[-1][1], len(cur), median(r for _, _, r in cur))
    return best


def _overlaps(block, bounds) -> bool:
    if not bounds:
        return True
    return block[0] <= bounds[1] and block[1] >= bounds[0]


def summarise(rows, dup_threshold, del_threshold, min_block_windows=3, call_bounds=None):
    """Per (sample, gene): locate the longest elevated/depleted BLOCK (a localized CNV is a
    small fraction of the window, so a block finder beats a whole-window median). A block is only
    called if it overlaps the gene's call window (call_bounds), which rejects sWGA-noise blocks
    elsewhere on the chromosome."""
    call_bounds = call_bounds or {}
    by = {}
    for r in rows:
        by.setdefault((r["sample"], r["gene"], r["cohort"]), []).append(
            (r["start"], r["end"], r["ratio"])
        )
    out = []
    for (s, gene, cohort), tiles in sorted(by.items()):
        tiles = sorted(tiles)
        valid = [(st, en, r) for st, en, r in tiles if r == r]
        gene_median = round(median(r for _, _, r in valid), 3) if valid else float("nan")
        bounds = call_bounds.get(gene)
        dup = _longest_block(tiles, lambda r: r >= dup_threshold)
        dele = _longest_block(tiles, lambda r: r <= del_threshold)
        # report the longest sustained block regardless of location (captures novel events);
        # in_call_region is an annotation for integrate, not a filter.
        call, block = "normal", None
        if dup and dup[2] >= min_block_windows:
            call, block = "dup", dup
        elif dele and dele[2] >= min_block_windows:
            call, block = "del", dele
        out.append(dict(
            sample=s, gene=gene, cohort=cohort, gene_median_ratio=gene_median,
            call=call,
            block_start=(block[0] if block else ""),
            block_end=(block[1] if block else ""),
            block_windows=(block[2] if block else 0),
            block_median_ratio=(round(block[3], 3) if block else ""),
            in_call_region=(_overlaps(block, bounds) if block else False),
        ))
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="mode", required=True)

    w = sub.add_parser("windows", help="build the combined tiled BED")
    w.add_argument("--call-regions", required=True)
    w.add_argument("--fai", required=True)
    w.add_argument("--flank", type=int, default=250000)
    w.add_argument("--tile", type=int, default=10000)
    w.add_argument("--step", type=int, default=5000)
    w.add_argument("--core-bed", help="core-genome BED for the __core__ (chromosome-median) tiles")
    w.add_argument("--out", required=True)

    pr = sub.add_parser("profile", help="compute coverage ratios from mosdepth regions")
    pr.add_argument("--regions", nargs="+", required=True, help="mosdepth *.regions.bed.gz (dir/glob ok)")
    pr.add_argument("--manifest", help="cohort manifest (sample<TAB>cohort) for the within-cluster median")
    pr.add_argument("--call-regions", help="call_regions.tsv; blocks must overlap a gene's call window to be called")
    pr.add_argument("--dup-threshold", type=float, default=1.5)
    pr.add_argument("--del-threshold", type=float, default=0.5)
    pr.add_argument("--min-block-windows", type=int, default=3)
    pr.add_argument("--out-windows", required=True, help="per-window ratios TSV")
    pr.add_argument("--out-summary", required=True, help="per (sample,gene) summary TSV")
    args = p.parse_args(argv)

    if args.mode == "windows":
        rows = build_windows(args.call_regions, args.fai, args.flank, args.tile, args.step, args.core_bed)
        with open(args.out, "w") as fo:
            for chrom, s, e, name in rows:
                fo.write(f"{chrom}\t{s}\t{e}\t{name}\n")
        print(f"naivecov windows: {len(rows)} tiles -> {args.out}", file=sys.stderr)
        return 0

    files = []
    for r in args.regions:
        pth = Path(r)
        if pth.is_dir():
            files += [str(x) for x in sorted(pth.glob("*.regions.bed.gz"))]
        elif any(ch in r for ch in "*?["):
            files += [str(x) for x in sorted(Path().glob(r))]
        else:
            files.append(r)
    rows = profile(files, args.manifest)
    with open(args.out_windows, "w") as fo:
        cols = ["sample", "cohort", "gene", "chrom", "start", "end", "sample_norm", "ratio"]
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(f"{r[c]:.4f}" if c in ("sample_norm", "ratio") else str(r[c]) for c in cols) + "\n")
    call_bounds = {}
    if args.call_regions:
        with open(args.call_regions, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                call_bounds[r["gene"]] = (int(r["call_start"]), int(r["call_end"]))
    summ = summarise(rows, args.dup_threshold, args.del_threshold, args.min_block_windows, call_bounds)
    with open(args.out_summary, "w") as fo:
        cols = ["sample", "gene", "cohort", "call", "block_start", "block_end",
                "block_windows", "block_median_ratio", "in_call_region", "gene_median_ratio"]
        fo.write("\t".join(cols) + "\n")
        for r in summ:
            fo.write("\t".join(str(r[c]) for c in cols) + "\n")
    n_dup = sum(1 for r in summ if r["call"] == "dup")
    n_del = sum(1 for r in summ if r["call"] == "del")
    print(f"naivecov profile: {len(summ)} (sample,gene) rows; {n_dup} dup, {n_del} del", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
