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

from pf_cnv import blockbed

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
def _open(fn, mode="rt"):
    fn = str(fn)
    return gzip.open(fn, mode) if fn.endswith(".gz") else open(fn, mode)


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


class WindowRatios:
    """The per-(sample, window) ratio rows, built ON DEMAND rather than held in a list.

    Materialising one dict per (sample, window) was the dominant memory term at cohort scale: a
    2,500-sample run is millions of rows, and a dict costs several times what the two floats in it
    do. Nothing needs them all at once -- the three consumers (the windows TSV, ``summarise`` and
    ``write_ratios_bed``) each make a single pass -- so rows are yielded one at a time and freed by
    the consumer. Allocation was never the problem; RETENTION was.

    Re-iterable on purpose: a bare generator would silently yield nothing on the second pass, which
    would look like an empty result rather than an error. Iterating recomputes one division per row,
    which is far cheaper than the memory it replaces.
    """

    __slots__ = ("_norm", "_windows", "_clusters", "_members", "_cmed")

    def __init__(self, norm, windows, clusters, members, cmed):
        self._norm, self._windows = norm, windows
        self._clusters, self._members, self._cmed = clusters, members, cmed

    def __iter__(self):
        for key, (gene, chrom, st, en) in self._windows:
            for c in self._clusters:
                cm = self._cmed.get((key, c))
                if cm is None:
                    continue
                for s in self._members[c]:
                    v = self._norm[s].get(key)
                    if v is None:
                        continue
                    yield dict(sample=s, cohort=c, gene=gene, chrom=chrom, start=st, end=en,
                               sample_norm=v, ratio=v / cm if cm > 0 else float("nan"))

    def __len__(self):
        return sum(1 for _ in self)


def profile(region_files, manifest_fn):
    """Return a :class:`WindowRatios` yielding rows: sample, cohort, gene, chrom, start, end,
    sample_norm, ratio. Lazily built -- see the class docstring for why it is not a list."""
    manifest = load_manifest(manifest_fn)
    # MEMORY. Everything here scales with COHORT SIZE, and it is PYTHON OBJECT overhead rather than
    # the numbers that dominates -- the same pathology cluster.py's streaming rewrite fixed. Two
    # rules keep the peak flat:
    #
    #   * NOTHING PER-SAMPLE IS HELD ACROSS SAMPLES. A sample is read, normalised and reduced to its
    #     `norm` entry inside ONE iteration, so its raw tiles and its per-chromosome medians die
    #     immediately. The two loops this replaced held every sample's tile list simultaneously
    #     before normalising any of them, which put the whole cohort in memory at once.
    #   * WINDOW KEYS ARE INTERNED through `canon`, so N_samples x N_windows equal-but-distinct
    #     tuples collapse to one object per window.
    #
    # What survives is `norm` (one float per sample per window), which is the irreducible part.
    norm: dict[str, dict[tuple, float]] = {}
    win_meta: dict[tuple, tuple] = {}
    canon: dict[tuple, tuple] = {}
    for fn in region_files:
        s = _sid(fn)
        core_by_chrom: dict[str, list[float]] = {}
        gene_rows = []
        for chrom, st, en, name, dp in read_regions_named(fn):
            if name == CORE_NAME:
                core_by_chrom.setdefault(chrom, []).append(dp)
            else:
                gene_rows.append((chrom, st, en, name, dp))
        chrom_med = {c: median(v) for c, v in core_by_chrom.items() if v}
        core_by_chrom = None
        ns = norm[s] = {}
        for chrom, st, en, gene, dp in gene_rows:
            med = chrom_med.get(chrom)
            # setdefault returns the FIRST tuple stored for this window, so every sample's norm dict
            # shares one key object per window. The lookup tuple built here is transient.
            key = canon.setdefault((chrom, st, en), (chrom, st, en))
            win_meta[key] = (gene, chrom, st, en)   # last gene wins, as before
            if med and med > 0:
                ns[key] = dp / med
        gene_rows = None

    samples = sorted(norm)

    # step 2: per-window median across samples IN THE SAME CLUSTER
    def cohort_of(s):
        return manifest.get(s, "all")

    clusters = sorted({cohort_of(s) for s in samples})
    cluster_members = {c: [s for s in samples if cohort_of(s) == c] for c in clusters}

    # Per-window, per-cluster median -- the only thing step 2 needs to keep. Everything else the
    # rows carry is already in `norm` / `win_meta`, so the rows themselves need not exist.
    cmed: dict[tuple, float] = {}
    for key, _meta in win_meta.items():
        for c in clusters:
            vals = [norm[s][key] for s in cluster_members[c] if key in norm[s]]
            if vals:
                cmed[(key, c)] = median(vals)
    return WindowRatios(norm, sorted(win_meta.items()), clusters, cluster_members, cmed)


def _longest_block(tiles, predicate, max_gap=0):
    """Longest run of tiles (sorted by start) satisfying predicate(ratio), tolerating interior GAPS of
    failing/NaN tiles up to `max_gap` bp so a real CNV whose per-window ratio dips briefly below the
    threshold is not split (e.g. the CRT amplicon is elevated ~400-438 kb but has 1-3 window
    dips <1.5x, incl. right over the gene body -- with no gap tolerance the block fragments and misses
    the gene). Returns (start, end, n_passing, median_ratio_of_passing) or None:
      * n_passing counts only tiles that satisfy the predicate (the evidence for the call);
      * start/end/median span the bridged block, but trailing failing tiles never extend the end."""
    best = None      # (start, end, n_pass, median)
    cur = []         # passing tiles in the current (possibly gap-bridged) block
    gap_start = None # start coord of the current run of consecutive failing tiles, or None

    def close():
        nonlocal best
        if cur and (best is None or len(cur) > best[2]):
            best = (cur[0][0], cur[-1][1], len(cur), median(r for _, _, r in cur))

    for st, en, ratio in tiles:
        if ratio == ratio and predicate(ratio):
            cur.append((st, en, ratio))
            gap_start = None
        elif cur:                       # a gap inside a potential block (ignore leading failures)
            if gap_start is None:
                gap_start = st
            if en - gap_start > max_gap:  # gap too wide -> end the block at the last passing tile
                close()
                cur = []
                gap_start = None
    close()
    return best


def _tile_in(st, en, bounds) -> bool:
    """Does tile [st, en) overlap the call window bounds=(lo, hi)? True when there are no bounds."""
    if not bounds:
        return True
    return st <= bounds[1] and en >= bounds[0]


def _best_block(tiles, dup_threshold, del_threshold, min_windows, min_len=0, max_gap=0):
    """Best dup/del block over `tiles`. Returns (call, block) with call 'dup'|'del'|'normal' and
    block (start, end, n, median_ratio) or None.

    A candidate qualifies only if it spans >= min_windows tiles AND >= min_len bp -- the bp gate
    decouples spike-robustness from window size, so finer tiles localise a block tightly without
    lowering the bar a short sWGA spike must clear. max_gap bridges brief interior dips (see
    _longest_block). Of the qualifying dup and del blocks the one covering MORE windows wins
    (tie -> dup). Preferring the longer block -- rather than dup unconditionally -- stops a tiny
    elevated spike at a deletion boundary from flipping a long deletion to a 'dup' (seen on hrp3
    SAMPLE06 at 1 kb tiles)."""
    cands = []
    dup = _longest_block(tiles, lambda r: r >= dup_threshold, max_gap)
    if dup and dup[2] >= min_windows and (dup[1] - dup[0]) >= min_len:
        cands.append(("dup", dup))
    dele = _longest_block(tiles, lambda r: r <= del_threshold, max_gap)
    if dele and dele[2] >= min_windows and (dele[1] - dele[0]) >= min_len:
        cands.append(("del", dele))
    if not cands:
        return "normal", None
    cands.sort(key=lambda cb: cb[1][2], reverse=True)  # stable: dup stays first on a tie
    return cands[0]


def summarise(rows, dup_threshold, del_threshold, min_block_windows=3, call_bounds=None,
              min_block_len=0, gene_bounds=None, max_gap=0):
    """Per (sample, gene): the PRIMARY call is the longest elevated/depleted block that OVERLAPS the
    gene's call window (call_bounds). Restricting the primary to in-region tiles means a small
    in-region event (e.g. an hrp2/hrp3 deletion spanning only a few kb of the broad window) is not
    hidden by a longer spurious block elsewhere -- the old "longest block anywhere" rule would report
    the false block and miss the real one.

    Separately, the longest block OUTSIDE the call window is reported in the novel_* columns as a
    discovery/QC annotation: a genuine novel event extending beyond the curated locus, or an sWGA-noise
    block worth being aware of. It does NOT drive the call. With no call_bounds for a gene, all tiles
    count as in-region (primary = longest block anywhere, no novel block).

    `covers_gene` (needs gene_bounds = {gene: (gene_start, gene_end)}) is the stricter, more useful
    flag: does the primary block actually hit the GENE BODY, not just land somewhere in the wide call
    window (an sWGA spike elsewhere in the 500 kb window is in_call_region but not covers_gene). The
    test depends on call type, mirroring the biology:
      * del -- the block only has to DELETE A PORTION of the gene => any overlap of the gene body;
      * dup -- the amplification should ENCOMPASS the gene => the block must span the whole gene body
               (block_start <= gene_start and block_end >= gene_end)."""
    call_bounds = call_bounds or {}
    gene_bounds = gene_bounds or {}
    by = {}
    chrom_of = {}
    for r in rows:
        k = (r["sample"], r["gene"], r["cohort"])
        by.setdefault(k, []).append((r["start"], r["end"], r["ratio"]))
        chrom_of[k] = r["chrom"]
    out = []
    for (s, gene, cohort), tiles in sorted(by.items()):
        chrom = chrom_of[(s, gene, cohort)]
        tiles = sorted(tiles)
        valid = [(st, en, r) for st, en, r in tiles if r == r]
        gene_median = round(median(r for _, _, r in valid), 3) if valid else float("nan")
        bounds = call_bounds.get(gene)

        in_tiles = [t for t in tiles if _tile_in(t[0], t[1], bounds)]
        out_tiles = [t for t in tiles if not _tile_in(t[0], t[1], bounds)] if bounds else []

        call, block = _best_block(in_tiles, dup_threshold, del_threshold, min_block_windows, min_block_len, max_gap)
        novel_call, novel = _best_block(out_tiles, dup_threshold, del_threshold, min_block_windows, min_block_len, max_gap)

        gbounds = gene_bounds.get(gene)
        if not block or gbounds is None:
            covers_gene = False
        elif call == "del":
            covers_gene = _tile_in(block[0], block[1], gbounds)          # deletes a portion of the gene
        else:  # dup: the amplification must span the whole gene body
            covers_gene = block[0] <= gbounds[0] and block[1] >= gbounds[1]

        out.append(dict(
            sample=s, gene=gene, cohort=cohort, chrom=chrom, gene_median_ratio=gene_median,
            call=call,
            block_start=(block[0] if block else ""),
            block_end=(block[1] if block else ""),
            block_windows=(block[2] if block else 0),
            block_median_ratio=(round(block[3], 3) if block else ""),
            in_call_region=(block is not None),
            covers_gene=covers_gene,
            # Raw bounds so the block BED can state a BARE overlap (pf_cnv.blockbed). `covers_gene`
            # above is a different, stricter and call-type-ASYMMETRIC predicate -- a dup must span
            # the gene, a del need only remove part of it -- so it cannot double as the shared
            # overlaps_gene field. Both are reported; they answer different questions.
            gene_start=(gbounds[0] if gbounds else ""),
            gene_end=(gbounds[1] if gbounds else ""),
            novel_call=novel_call,
            novel_start=(novel[0] if novel else ""),
            novel_end=(novel[1] if novel else ""),
            novel_windows=(novel[2] if novel else 0),
            novel_median_ratio=(round(novel[3], 3) if novel else ""),
        ))
    return out


# --------------------------------------------------------------------------- BED outputs
def _ratio_score(ratio: float) -> int:
    """Map a copy-ratio to a BED score (0-1000): ratio*100 so 1x->100, 0.5x->50, 2x->200 (>=10x
    saturates). Lets a browser colour/scale a window track; the exact ratio stays in the name."""
    if ratio != ratio:  # NaN
        return 0
    return max(0, min(1000, round(ratio * 100)))


def write_blocks_bed(summ, out_fn) -> None:
    """Called blocks as BED6, browser-loadable and bedtools-intersectable with the het/gCNV block
    BEDs. One line per called PRIMARY (in-region) block and one per NOVEL (out-of-region) block.
    Coords are already 0-based half-open (they come straight from mosdepth tile coordinates).

    The primary-block name carries a 3rd token = the gene-coverage tier (the two are distinct: an
    in-region block may or may not hit the gene body):
      * sample|gene|<call>|covers_gene  -- block covers the gene (del: overlaps; dup: encompasses);
      * sample|gene|<call>|in_region    -- longest in-call-window block, but does NOT cover the gene;
      * sample|gene|novel_<call>        -- longest block OUTSIDE the call window (never covers gene).
    So grep '|covers_gene' for the high-confidence set. The block-window count is appended as a
    |nwin<N> token AND is the score = block_windows, UNCAPPED (may exceed BED's 1000 max on purpose,
    so the true window count survives). strand always '+' (regions are strandless -- '+' keeps
    downstream tools that require a valid BED strand happy). Empty file when nothing called."""
    with _open(out_fn, "wt") as fo:
        for r in summ:
            chrom = r["chrom"]
            # Shared schema -- see pf_cnv.blockbed. Two things changed shape here: the old tier
            # token was a BARE `covers_gene`/`in_region` whose meaning depended on its position,
            # and `novel_dup` folded two facts into one word. Now the type is always just dup/del
            # and novelty is its own key=value, so grouping by type works across every track.
            gs = int(r["gene_start"]) if r.get("gene_start") not in (None, "") else None
            ge = int(r["gene_end"]) if r.get("gene_end") not in (None, "") else None
            if r["call"] != "normal" and r["block_start"] != "":
                bs, be = int(r["block_start"]), int(r["block_end"])
                name = blockbed.name(r["sample"], r["gene"], r["call"], bs, be, gs, ge,
                                     f"nwin={r['block_windows']}", "novel=FALSE")
                # naivecov's own asymmetric predicate, kept as a third extra: it is what the
                # calling logic uses, and it is NOT the same question as the shared overlaps_gene.
                name += f"|covers_gene={'TRUE' if r['covers_gene'] else 'FALSE'}"
                fo.write(f"{chrom}\t{bs}\t{be}\t{name}\t{int(r['block_windows'])}\t+\n")
            if r["novel_call"] != "normal" and r["novel_start"] != "":
                # A novel block is by construction OUTSIDE the call window, so it is reported
                # against `outside_target` rather than borrowing the gene's name -- reporting it as
                # e.g. "MDR1" is what once produced labels 85 kb from MDR1.
                bs, be = int(r["novel_start"]), int(r["novel_end"])
                name = blockbed.name(r["sample"], blockbed.OUTSIDE, r["novel_call"], bs, be,
                                     bs, bs, f"nwin={r['novel_windows']}", "novel=TRUE")
                name += "|covers_gene=FALSE"
                fo.write(f"{chrom}\t{bs}\t{be}\t{name}\t{int(r['novel_windows'])}\t+\n")


def write_ratios_bed(rows, out_fn) -> None:
    """Every per-window copy-ratio as BED6, for plotting raw ratios across a region alongside the
    block/gCNV/het tracks. Coords are 0-based half-open (mosdepth tile coordinates).

    name  = sample|gene|<ratio>   (ratio to 3 dp, so the exact value survives the score cap)
    score = ratio*100 capped 0-1000 (see _ratio_score);  strand always '+'.
    Large + multi-sample, so gzip by giving out_fn a .gz suffix; filter one sample with e.g.
    `zgrep '|SAMPLE03|' file.bed.gz`."""
    with _open(out_fn, "wt") as fo:
        for r in rows:
            ratio = r["ratio"]
            name = f"{r['sample']}|{r['gene']}|{ratio:.3f}"
            fo.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{name}\t{_ratio_score(ratio)}\t+\n")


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
    pr.add_argument("--call-regions", help="call_regions.onebased.tsv; blocks must overlap a gene's call window to be called")
    pr.add_argument("--dup-threshold", type=float, default=1.5)
    pr.add_argument("--del-threshold", type=float, default=0.5)
    pr.add_argument("--min-block-windows", type=int, default=3)
    pr.add_argument("--min-block-len", type=int, default=0,
                    help="minimum block span in bp (decouples spike-robustness from window size)")
    pr.add_argument("--block-max-gap", type=int, default=0,
                    help="bridge interior dips up to this many bp so a real CNV isn't split by brief "
                         "sub-threshold windows")
    pr.add_argument("--out-windows", required=True, help="per-window ratios TSV")
    pr.add_argument("--out-summary", required=True, help="per (sample,gene) summary TSV")
    pr.add_argument("--out-blocks-bed", help="called blocks as BED6 (primary + novel)")
    pr.add_argument("--out-ratios-bed", help="per-window ratios as BED6 (.gz recommended)")
    args = p.parse_args(argv)

    if args.mode == "windows":
        rows = build_windows(args.call_regions, args.fai, args.flank, args.tile, args.step, args.core_bed)
        with _open(args.out, "wt") as fo:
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
    with _open(args.out_windows, "wt") as fo:
        cols = ["sample", "cohort", "gene", "chrom", "start", "end", "sample_norm", "ratio"]
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(f"{r[c]:.4f}" if c in ("sample_norm", "ratio") else str(r[c]) for c in cols) + "\n")
    call_bounds = {}
    gene_bounds = {}
    if args.call_regions:
        with open(args.call_regions, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                call_bounds[r["gene"]] = (int(r["call_start"]), int(r["call_end"]))
                gene_bounds[r["gene"]] = (int(r["gene_start"]), int(r["gene_end"]))
    summ = summarise(rows, args.dup_threshold, args.del_threshold, args.min_block_windows,
                     call_bounds, args.min_block_len, gene_bounds, args.block_max_gap)
    with _open(args.out_summary, "wt") as fo:
        cols = ["sample", "gene", "cohort", "call", "block_start", "block_end",
                "block_windows", "block_median_ratio", "in_call_region", "covers_gene",
                "novel_call", "novel_start", "novel_end", "novel_windows", "novel_median_ratio",
                "gene_median_ratio"]
        fo.write("\t".join(cols) + "\n")
        for r in summ:
            fo.write("\t".join(str(r[c]) for c in cols) + "\n")
    if args.out_blocks_bed:
        write_blocks_bed(summ, args.out_blocks_bed)
    if args.out_ratios_bed:
        write_ratios_bed(rows, args.out_ratios_bed)
    n_dup = sum(1 for r in summ if r["call"] == "dup")
    n_del = sum(1 for r in summ if r["call"] == "del")
    print(f"naivecov profile: {len(summ)} (sample,gene) rows; {n_dup} dup, {n_del} del", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
