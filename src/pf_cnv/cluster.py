"""De-novo cohort assignment by coverage-bias clustering.

Different library preps (sWGA vs gDNA/MDA vs ...) impose different, reproducible coverage
biases across the genome. gCNV should only model together samples that share a bias, so this
module clusters samples by their genome-wide relative-coverage profile and emits a cohort
manifest (sample<TAB>cohort) that the coverage_gcnv subworkflow consumes.

Method:
  1. mosdepth mean depth per fixed core-genome window (computed upstream; this module reads the
     per-sample ``*.regions.bed.gz``).
  2. Build a samples x windows matrix; keep windows callable in most samples.
  3. Per-sample normalise to the sample median, then log2 -> the bias *shape*, free of global
     depth. (A sample twice as deep but with the same bias clusters with its prep-mates.)
  4. Hierarchical clustering on correlation distance (Ward linkage by default), cut into k clusters
     or at a distance threshold.

Depth is removed per sample and the distance is correlation-based, so samples group by the shape of
their bias, not its magnitude.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist, squareform


def _open(fn: str | Path):
    fn = str(fn)
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)


def _iter_regions(fn: str | Path):
    """Yield ((chrom, start, end), depth) from a mosdepth regions.bed(.gz), streaming."""
    with _open(fn) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield (f[0], int(f[1]), int(f[2])), float(f[-1])


def read_regions(fn: str | Path) -> dict[tuple[str, int, int], float]:
    """Read a mosdepth regions.bed(.gz): chrom start end [name] depth -> {window: depth}."""
    return dict(_iter_regions(fn))


def sample_id_from_path(fn: str | Path) -> str:
    name = Path(fn).name
    for suf in (".regions.bed.gz", ".regions.bed"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return Path(fn).stem


def read_exclude_regions(paths) -> dict:
    """call_regions / extra_regions TSVs -> {chrom: [(start, end), ...]} to drop from clustering.

    Clustering should group samples by library bias, but it runs on depth, and a CNV is a depth signal
    too. A complete deletion is far larger in log depth than any prep effect, so a few such windows
    can dominate the distance. Carriers would then cluster together, leaving a cluster with too few
    CNV-neutral samples to train gCNV on.
    """
    out: dict[str, list] = {}
    for path in paths or ():
        with open(path, newline="") as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            for r in rdr:
                if not r.get("chrom") or not r.get("call_start"):
                    continue
                try:
                    a, b = int(r["call_start"]), int(r["call_end"])
                except (ValueError, TypeError):
                    continue
                out.setdefault(r["chrom"], []).append((a, b))
    return out


def build_matrix(
    region_files: list[str | Path],
    min_callable_frac: float = 0.9,
    min_window_depth: float = 1.0,
    use_median: bool = False,
    # Add new parameters after use_median: the first four are a positional contract with callers.
    exclude: dict | None = None,
) -> tuple[list[str], list[tuple], np.ndarray]:
    """Return (samples, windows, matrix[n_samples, n_windows]) of mean depth.

    Windows are sorted and restricted to those present in every sample. With `use_median`, a window is
    kept on its median depth across samples instead of on `min_callable_frac`. `exclude` is the
    output of read_exclude_regions().

    Each file is streamed into a preallocated array, because one {window: depth} dict per sample
    takes many times the memory of the matrix.
    """
    by_sample = sorted((sample_id_from_path(fn), fn) for fn in region_files)
    samples = [sid for sid, _ in by_sample]

    # window grid from the first file; a window absent there cannot survive the
    # all-samples intersection anyway, so it is not a candidate.
    grid = [w for w, _ in _iter_regions(by_sample[0][1])]
    col = {w: i for i, w in enumerate(grid)}

    mat = np.full((len(samples), len(grid)), np.nan, dtype=float)
    for row, (_sid, fn) in enumerate(by_sample):
        for w, depth in _iter_regions(fn):
            j = col.get(w)
            if j is not None:
                mat[row, j] = depth

    # NaN == the window was missing in at least one sample -> same as the intersection
    present = ~np.isnan(mat).any(axis=0)
    order = sorted(range(len(grid)), key=lambda i: grid[i])
    keep_cols = [i for i in order if present[i]]

    # keep windows callable (depth >= min) in >= min_callable_frac of samples
    mat = mat[:, keep_cols]
    windows = [grid[i] for i in keep_cols]
    if use_median:
        # The fraction rule drops a window that enough carriers have deleted, so a common deletion
        # leaves the locus with no windows, which looks like a clean negative. The median tolerates up
        # to 50% carriers and still drops unmappable windows, whose median is ~0.
        keep = np.median(mat, axis=0) >= min_window_depth
    else:
        callable_frac = (mat >= min_window_depth).mean(axis=0)
        keep = callable_frac >= min_callable_frac
    windows = [w for w, k in zip(windows, keep) if k]
    mat = mat[:, keep]
    if exclude:
        drop = np.array([any(b > w[1] and a < w[2] for a, b in exclude.get(w[0], ()))
                         for w in windows], dtype=bool)
        if drop.any():
            print(f"cluster: dropping {int(drop.sum())} of {len(windows)} windows overlapping "
                  f"known CNV loci -- a complete deletion there outweighs every bias difference "
                  f"and makes carriers cluster with each other", file=sys.stderr)
            windows = [w for w, d in zip(windows, drop) if not d]
            mat = mat[:, ~drop]
    return samples, windows, mat


def normalise(mat: np.ndarray, inplace: bool = False,
              min_ratio: float | None = None,
              pseudocount: float | None = None) -> np.ndarray:
    """Per-sample median-normalise then log2 -> bias shape, global depth removed.

    `inplace=True` overwrites the caller's array instead of allocating copies, which matters for large
    cohorts. Only pass it when the input is not needed afterwards.

    `min_ratio` floors the depth ratio. Without it, a window at zero depth becomes NaN and is imputed
    with the column mean, so a complete deletion reads as average.

    `pseudocount` takes precedence over `min_ratio` and forms (depth + c) / (median + c). It never
    gives a non-positive ratio, so nothing is imputed, and it keeps the depth information: a zero in a
    deep sample is lower than a zero in a shallow one. Unlike the floor, it shifts every window.

    Both are off by default, which is what clustering uses. covscan sets `min_ratio`.
    """
    med = np.median(mat, axis=1, keepdims=True)
    med[med == 0] = 1.0
    if pseudocount is not None:
        rel = mat if inplace else mat.copy()
        rel += pseudocount
        rel /= (med + pseudocount)
    else:
        rel = mat if inplace else mat / med
        if inplace:
            rel /= med
    if pseudocount is not None:
        pass
    elif min_ratio is not None:
        np.maximum(rel, min_ratio, out=rel)
    else:
        rel[rel <= 0] = np.nan
    logrel = np.log2(rel, out=rel) if inplace else np.log2(rel)
    # impute any residual nan with the column mean (with min_ratio set there should be none)
    col_mean = np.nanmean(logrel, axis=0)
    idx = np.where(np.isnan(logrel))
    logrel[idx] = np.take(col_mean, idx[1])
    return logrel


def cluster(
    logrel: np.ndarray,
    k: int | None,
    distance_threshold: float | None,
    method: str = "ward",
) -> tuple[np.ndarray, np.ndarray]:
    """Return (labels, linkage). Cut by k clusters or by a correlation-distance threshold.

    Correlation distance is computed as Z @ Z.T on standardised rows rather than with `pdist`, which
    gives the same values but is slower and needs another samples x windows copy in memory.
    """
    z = logrel - logrel.mean(axis=1, keepdims=True)
    norms = np.sqrt((z * z).sum(axis=1, keepdims=True))
    norms[norms == 0] = 1.0
    z /= norms
    corr = z @ z.T
    np.clip(corr, -1.0, 1.0, out=corr)
    dist = squareform(1.0 - corr, checks=False)
    Z = linkage(dist, method=method)
    if k is not None:
        labels = fcluster(Z, t=k, criterion="maxclust")
    elif distance_threshold is not None:
        labels = fcluster(Z, t=distance_threshold, criterion="distance")
    else:
        raise ValueError("provide either k or distance_threshold")
    return labels, Z


def centroids(logrel: np.ndarray, labels: np.ndarray) -> dict[int, np.ndarray]:
    """Per-cluster centroid = median of member profiles (robust to outliers). {label: vector}."""
    return {int(lab): np.median(logrel[labels == lab], axis=0) for lab in np.unique(labels)}


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--regions", nargs="+", required=True,
                   help="mosdepth *.regions.bed.gz files (or a directory / glob)")
    p.add_argument("--k", type=int, help="number of clusters (mutually exclusive with --distance-threshold)")
    p.add_argument("--distance-threshold", type=float, help="correlation-distance cut height")
    p.add_argument("--linkage", default="ward", choices=["ward", "average", "complete", "single"])
    p.add_argument("--min-median-depth", type=float, default=0.0,
                   help="drop samples whose raw median depth over the clustering windows is below "
                        "this, and report them. 0 = off. A very shallow sample cannot be called and "
                        "also degrades the null of the cluster it joins, but a high cutoff discards "
                        "samples that could still be called, so check the --out-excluded report "
                        "before raising it.")
    p.add_argument("--out-excluded",
                   help="TSV of the samples --min-median-depth removed, with the depth that got "
                        "them removed and the cutoff, so the cutoff can be revisited without a "
                        "re-run. Written (header-only) even when nothing is dropped.")
    p.add_argument("--exclude-regions", nargs="*", default=None,
                   help="call_regions.onebased.tsv / extra_regions.onebased.tsv whose "
                        "call_start..call_end windows are dropped before clustering. Clustering is "
                        "meant to group by library bias, but a complete deletion is a much larger "
                        "depth signal than any bias difference and would make carriers cluster with "
                        "each other.")
    p.add_argument("--min-callable-frac", type=float, default=0.9)
    p.add_argument("--min-window-depth", type=float, default=1.0)
    p.add_argument("--cohort-prefix", default="cohort", help="cohort label prefix (e.g. cohort1)")
    p.add_argument("--out", required=True, help="output cohort manifest TSV (sample<TAB>cohort)")
    p.add_argument("--out-profile", help="optional: per-sample QC (median depth, n_windows, cluster)")
    p.add_argument("--out-centroids", help="optional: per-cluster centroid over the clustering windows "
                   "(chrom start end + one column per cohort). Feed to `pf_cnv.cluster_match` to route "
                   "NEW samples to the nearest cluster's trained model.")
    args = p.parse_args(argv)

    # expand directories / globs
    files: list[str] = []
    for r in args.regions:
        pth = Path(r)
        if pth.is_dir():
            files += [str(x) for x in sorted(pth.glob("*.regions.bed.gz"))]
        elif any(ch in r for ch in "*?["):
            files += [str(x) for x in sorted(Path().glob(r))]
        else:
            files.append(r)
    if not files:
        p.error("no region files found")
    if args.k is None and args.distance_threshold is None:
        p.error("provide --k or --distance-threshold (a distance cut generalises across "
                "projects, where the number of biases varies)")

    samples, windows, mat = build_matrix(files, args.min_callable_frac, args.min_window_depth,
                                         exclude=read_exclude_regions(args.exclude_regions))
    # Take the raw median depth for --out-profile before normalise(inplace=True) overwrites `mat`:
    # the median of a normalised row is 0 by construction.
    raw_median_depth = np.median(mat, axis=1)

    # Apply the depth gate before clustering, so a shallow sample never enters a cluster's null.
    # Dropping it from the manifest alone is not enough: covscan puts unlisted samples in an
    # "unassigned" group rather than ignoring them.
    dropped: list[tuple[str, float]] = []
    if args.min_median_depth > 0:
        keep_s = raw_median_depth >= args.min_median_depth
        dropped = [(s, float(d)) for s, d, k in zip(samples, raw_median_depth, keep_s) if not k]
        if dropped:
            print(f"cluster: dropping {len(dropped)} of {len(samples)} samples below "
                  f"--min-median-depth {args.min_median_depth} "
                  f"(shallowest {min(d for _s, d in dropped):.2f}x, "
                  f"deepest dropped {max(d for _s, d in dropped):.2f}x)", file=sys.stderr)
        if not keep_s.any():
            raise SystemExit(f"cluster: --min-median-depth {args.min_median_depth} removed EVERY "
                             f"sample (max depth {raw_median_depth.max():.2f}x) -- lower it")
        samples = [s for s, k in zip(samples, keep_s) if k]
        mat = mat[keep_s]
        raw_median_depth = raw_median_depth[keep_s]

    if args.out_excluded:
        with open(args.out_excluded, "w") as fo:
            fo.write("sample\tmedian_depth\tcutoff\treason\n")
            for s, d in dropped:
                fo.write(f"{s}\t{d:.2f}\t{args.min_median_depth:g}\tbelow_min_median_depth\n")

    logrel = normalise(mat, inplace=True)   # the CLI owns `mat`; see normalise()
    labels, _ = cluster(logrel, args.k, args.distance_threshold, args.linkage)

    with open(args.out, "w") as fo:
        fo.write("sample\tcohort\n")
        for s, lab in zip(samples, labels):
            fo.write(f"{s}\t{args.cohort_prefix}{lab}\n")

    if args.out_profile:
        with open(args.out_profile, "w") as fo:
            fo.write("sample\tmedian_depth\tn_windows\tcohort\n")
            for s, m, lab in zip(samples, raw_median_depth, labels):
                fo.write(f"{s}\t{m:.2f}\t{len(windows)}\t{args.cohort_prefix}{lab}\n")

    if args.out_centroids:
        cents = centroids(logrel, labels)
        cols = sorted(cents)
        with open(args.out_centroids, "w") as fo:
            fo.write("chrom\tstart\tend\t" + "\t".join(f"{args.cohort_prefix}{c}" for c in cols) + "\n")
            for i, (chrom, s0, e0) in enumerate(windows):
                fo.write(f"{chrom}\t{s0}\t{e0}\t" + "\t".join(f"{cents[c][i]:.5f}" for c in cols) + "\n")

    # stderr summary
    uniq, counts = np.unique(labels, return_counts=True)
    print(f"cluster: {len(samples)} samples x {mat.shape[1]} windows -> "
          f"{len(uniq)} clusters: " + ", ".join(f"{args.cohort_prefix}{u}={c}" for u, c in zip(uniq, counts)),
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
