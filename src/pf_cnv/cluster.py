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
  4. Correlation-distance hierarchical clustering (average linkage); cut into k clusters.

The point is grouping by bias, so the profile is normalised per sample (depth removed) and
distance is correlation-based (shape, not magnitude).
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
    """call_regions.onebased.tsv / extra_regions.onebased.tsv -> {chrom: [(start, end), ...]} to drop from clustering.

    WHY CLUSTERING MUST NOT SEE THE CALL REGIONS. The clustering exists to group samples by LIBRARY
    BIAS, but it is computed on depth, and a CNV is a depth signal too -- a far bigger one. Measured
    on the 2204-sample run: 4 windows of 2083 (0.19% of the genome scanned) explained **60.7%** of
    the centroid separation between the chr05/chr07 carrier cluster and its nearest neighbour, and
    the two biggest contributors were the chr05 deletion windows at |diff| 8.0 and 7.6 against a
    genuine between-cluster bias difference of ~1.0. A COMPLETE deletion is an order of magnitude
    larger in log-depth than any prep effect, so a handful of windows outweighs the other 2079.

    The consequence is self-segregation: carriers cluster with each other, that cluster is then
    neutral-poor, and gCNV cannot train on it. On this run 92% of chr05/chr07 carriers landed in one
    cluster with 8 neutrals (skipped by gcnv_min_cluster_neutrals), 51% of hrp3 and 43% of hrp2
    likewise. Excluding these windows costs ~1% of the genome and removes the mechanism.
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
    # NEW PARAMETERS GO AFTER use_median. covscan.main calls this POSITIONALLY with four arguments
    # (..., args.median_callable), so inserting anything before use_median silently rebinds that
    # bool -- which is exactly what happened when `exclude` was added in the middle: covscan died
    # with "'bool' object has no attribute 'get'", and had it not died, use_median would have
    # quietly reverted to False and taken the median callability rule with it.
    exclude: dict | None = None,
) -> tuple[list[str], list[tuple], np.ndarray]:
    """Return (samples, windows, matrix[n_samples, n_windows]) of mean depth.

    Streams each file straight into a preallocated array rather than holding one
    {window: depth} dict per sample. Holding them all (plus the n-way set intersection
    over tuple keys) cost ~25x the array itself -- 7.2 GB for 602 samples x 41.7k
    windows, which OOM-killed COVERAGE_CLUSTER twice before the retry ladder reached
    9 GB. Output is unchanged: windows still come out sorted and restricted to those
    present in every sample.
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
        # SELECTION ON OUTCOME. The fraction rule asks "is this window covered in >=90% of
        # samples", which a real deletion polymorphism fails BY BEING REAL: every carrier reads
        # zero there. On the hrp benchmark cohort that silently deleted every chr13 window past
        # 2.807 Mb -- callable fraction 78-88%, just under the bar -- so hrp3 (2,840,727) had no
        # windows and covscan returned `none` for all 1,617 samples, looking like a clean negative
        # rather than a blind spot. The median is robust to carriers up to 50% prevalence while
        # still dropping genuinely unmappable windows, whose median is ~0.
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

    `inplace=True` reuses the caller's array instead of building `rel` and `logrel` as separate
    copies. At 1,872 samples x 41.5k windows each copy is 0.62 GB, so the copying version peaks
    near 1.9 GB before the distance step has even started -- which is most of a 3 GB reservation.
    Only pass it where the input is a throwaway (the CLI owns its matrix; cluster_explore does not).

    `min_ratio` FLOORS the depth ratio instead of discarding non-positive values. Without it a
    window at zero depth becomes NaN and is then imputed with the COLUMN MEAN -- so a complete
    homozygous deletion, the strongest signal there is, comes out reading as perfectly average.
    Verified: hrp3-deleted samples have raw depth 0.000 across the gene, and landed within 0.2
    log2 of the column mean. The "(rare)" in the imputation comment was the wrong assumption --
    zero depth is not an edge case in a haploid genome, it is what a deletion looks like.
    `pseudocount` is the better-founded version of the same idea and takes precedence: it forms
    (depth + c) / (median + c), the standard treatment for the log of a count. It CANNOT produce a
    non-positive ratio, so nothing is discarded and nothing is imputed -- and unlike a flat ratio
    floor it keeps the depth information. Zero coverage at 100x median lands at log2 -6.7 while
    zero at 10x lands at -3.5, which is right: a zero read out of 100 expected is much stronger
    evidence of deletion than a zero out of 10.

    Both are OFF by default so clustering output stays byte-identical; covscan opts in.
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

    Correlation distance is computed as a Gram matrix rather than with `pdist`, which OOM-killed
    this step at 1,872 samples (exit 139 then 137) after every one of the 1,873 mosdepth tasks had
    succeeded. `pdist(metric="correlation")` row-standardises internally, so it holds its own copy
    of a samples x windows matrix on top of the ~1.9 GB `normalise` already peaks at -- ~2.5 GB
    against a 3 GB reservation. Standardising once and taking Z @ Z.T is the same arithmetic in a
    single BLAS call: the n x n output is 28 MB at this size, and it is faster besides.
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
                   help="drop samples whose RAW median depth over the clustering windows is below "
                        "this, and report them. 0 = off. Nearly every line in this pipeline is a "
                        "coverage measure, so a sample too shallow to call is not merely uncallable "
                        "-- it is a liability: it joins a cluster, enters that cluster's null, and "
                        "degrades the samples around it. But excluding is NOT free. Measured on the "
                        "2204-sample cohort, cutoff -> (dropped, known carriers, carriers CURRENTLY "
                        "called): 1 -> (37, 15, 3); 2 -> (62, 20, 4); 3 -> (79, 24, 7); "
                        "5 -> (120, 42, 22). The knee is between 3 and 5, so prefer 1-2 and treat 5 "
                        "as aggressive. Read the --out-excluded report before raising it.")
    p.add_argument("--out-excluded",
                   help="TSV of the samples --min-median-depth removed, with the depth that got "
                        "them removed and the cutoff, so the cutoff can be revisited without a "
                        "re-run. Written (header-only) even when nothing is dropped.")
    p.add_argument("--exclude-regions", nargs="*", default=None,
                   help="call_regions.onebased.tsv / extra_regions.onebased.tsv whose call_start..call_end windows are "
                        "DROPPED before clustering. Clustering is meant to group by library bias, "
                        "but it runs on depth and a complete deletion is ~8x larger there than any "
                        "bias difference -- on the 2204-sample run 4 windows (0.19%% of the genome) "
                        "explained 60.7%% of one cluster's separation, so carriers self-segregated "
                        "into a cluster with too few neutrals for gCNV to train on.")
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
    # Per-sample raw median depth for --out-profile, captured BEFORE normalise(): with
    # `inplace=True` that call OVERWRITES `mat` with log2 ratios, and the median of a per-sample
    # median-normalised log2 ratio is log2(1) = 0 by construction -- so reading it afterwards wrote
    # 0.00 for every sample and the column was silently useless as the depth sanity check it is
    # meant to be.
    raw_median_depth = np.median(mat, axis=1)

    # Depth gate BEFORE clustering, so a too-shallow sample never joins a cluster and never
    # reaches that cluster's null. Dropping it from the manifest alone would not be enough:
    # covscan maps an unlisted sample to an "unassigned" group rather than ignoring it.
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
