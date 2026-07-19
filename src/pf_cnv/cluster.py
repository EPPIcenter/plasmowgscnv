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
import gzip
import sys
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist


def _open(fn: str | Path):
    fn = str(fn)
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)


def read_regions(fn: str | Path) -> dict[tuple[str, int, int], float]:
    """Read a mosdepth regions.bed(.gz): chrom start end [name] depth -> {window: depth}."""
    out: dict[tuple[str, int, int], float] = {}
    with _open(fn) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            depth = float(f[-1])
            out[(f[0], int(f[1]), int(f[2]))] = depth
    return out


def sample_id_from_path(fn: str | Path) -> str:
    name = Path(fn).name
    for suf in (".regions.bed.gz", ".regions.bed"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return Path(fn).stem


def build_matrix(
    region_files: list[str | Path],
    min_callable_frac: float = 0.9,
    min_window_depth: float = 1.0,
) -> tuple[list[str], list[tuple], np.ndarray]:
    """Return (samples, windows, matrix[n_samples, n_windows]) of mean depth."""
    per_sample = {}
    for fn in region_files:
        per_sample[sample_id_from_path(fn)] = read_regions(fn)
    samples = sorted(per_sample)
    # windows present in all samples
    common = set.intersection(*(set(d) for d in per_sample.values()))
    windows = sorted(common)
    mat = np.array([[per_sample[s][w] for w in windows] for s in samples], dtype=float)

    # keep windows callable (depth >= min) in >= min_callable_frac of samples
    callable_frac = (mat >= min_window_depth).mean(axis=0)
    keep = callable_frac >= min_callable_frac
    windows = [w for w, k in zip(windows, keep) if k]
    mat = mat[:, keep]
    return samples, windows, mat


def normalise(mat: np.ndarray) -> np.ndarray:
    """Per-sample median-normalise then log2 -> bias shape, global depth removed."""
    med = np.median(mat, axis=1, keepdims=True)
    med[med == 0] = 1.0
    rel = mat / med
    rel[rel <= 0] = np.nan
    logrel = np.log2(rel)
    # impute any residual nan with the column mean (rare)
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
    """Return (labels, linkage). Cut by k clusters or by a correlation-distance threshold."""
    dist = pdist(logrel, metric="correlation")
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

    samples, windows, mat = build_matrix(files, args.min_callable_frac, args.min_window_depth)
    logrel = normalise(mat)
    labels, _ = cluster(logrel, args.k, args.distance_threshold, args.linkage)

    with open(args.out, "w") as fo:
        fo.write("sample\tcohort\n")
        for s, lab in zip(samples, labels):
            fo.write(f"{s}\t{args.cohort_prefix}{lab}\n")

    if args.out_profile:
        med = np.median(mat, axis=1)
        with open(args.out_profile, "w") as fo:
            fo.write("sample\tmedian_depth\tn_windows\tcohort\n")
            for s, m, lab in zip(samples, med, labels):
                fo.write(f"{s}\t{m:.2f}\t{mat.shape[1]}\t{args.cohort_prefix}{lab}\n")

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
