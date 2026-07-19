"""Match NEW samples to the nearest saved coverage-bias cluster.

Companion to ``pf_cnv.cluster``: given a per-cluster centroid file (``cluster --out-centroids``) and
new samples' mosdepth ``*.regions.bed.gz`` over the SAME clustering windows, assign each sample to
the cluster whose centroid its normalised coverage profile is closest to (correlation distance).
Emits a cohort manifest (sample<TAB>cohort) -- the pipeline then trains/uses one gCNV model per
cluster, so each sample is called against a model built from its own coverage-bias group.

Distance is 1 - Pearson correlation over the shared windows (shape, not magnitude -- same feature as
clustering). A sample whose nearest centroid is beyond ``--max-distance`` is labelled ``unassigned``
(or routed to ``--fallback-cohort``) rather than forced into a poor match.

NOTE: matching is only as useful as the cluster structure is real. On coverage-continuum data
(no natural clusters) everything collapses to one cluster and this is a no-op; prefer clustering by
a known covariate (prep type) there. See bin/cluster_explore.py to check for real structure first.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from pf_cnv.cluster import read_regions, sample_id_from_path


def read_centroids(fn: str | Path) -> tuple[list[tuple[str, int, int]], list[str], np.ndarray]:
    """Read a `cluster --out-centroids` TSV -> (windows, cluster_names, matrix[n_windows, n_clusters])."""
    windows: list[tuple[str, int, int]] = []
    rows: list[list[float]] = []
    with open(fn) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        names = header[3:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            windows.append((f[0], int(f[1]), int(f[2])))
            rows.append([float(x) for x in f[3:]])
    return windows, names, np.array(rows, dtype=float)


def sample_vector(regions: dict[tuple[str, int, int], float],
                  windows: list[tuple[str, int, int]]) -> np.ndarray:
    """Normalised (median-relative log2) coverage over the centroid windows; missing/zero -> 0 (neutral)."""
    depth = np.array([regions.get(w, np.nan) for w in windows], dtype=float)
    med = np.nanmedian(depth)
    if not np.isfinite(med) or med <= 0:
        med = 1.0
    rel = depth / med
    with np.errstate(invalid="ignore", divide="ignore"):
        logrel = np.log2(rel)
    logrel[~np.isfinite(logrel)] = 0.0
    return logrel


def assign(vec: np.ndarray, cent: np.ndarray, names: list[str],
           max_distance: float | None) -> tuple[str, float]:
    """Nearest centroid by correlation distance (1 - Pearson). Returns (cluster_name_or_'', distance)."""
    dists = []
    for j in range(cent.shape[1]):
        c = cent[:, j]
        if np.std(vec) == 0 or np.std(c) == 0:
            d = 1.0
        else:
            d = 1.0 - float(np.corrcoef(vec, c)[0, 1])
        dists.append(d)
    j = int(np.argmin(dists))
    if max_distance is not None and dists[j] > max_distance:
        return "", dists[j]
    return names[j], dists[j]


def _expand(specs: list[str]) -> list[str]:
    files: list[str] = []
    for r in specs:
        pth = Path(r)
        if pth.is_dir():
            files += [str(x) for x in sorted(pth.glob("*.regions.bed.gz"))]
        elif any(ch in r for ch in "*?["):
            files += [str(x) for x in sorted(Path().glob(r))]
        else:
            files.append(r)
    return files


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--centroids", required=True, help="per-cluster centroid TSV from `cluster --out-centroids`")
    p.add_argument("--regions", nargs="+", required=True,
                   help="new samples' mosdepth *.regions.bed.gz (dir / glob / list) over the clustering windows")
    p.add_argument("--max-distance", type=float,
                   help="if the nearest centroid is farther than this, label 'unassigned' (or --fallback-cohort)")
    p.add_argument("--fallback-cohort", help="cohort to assign when beyond --max-distance (default: 'unassigned')")
    p.add_argument("--out", required=True, help="output cohort manifest TSV (sample<TAB>cohort)")
    p.add_argument("--out-distances", help="optional: sample<TAB>cohort<TAB>distance for auditing")
    args = p.parse_args(argv)

    windows, names, cent = read_centroids(args.centroids)
    files = _expand(args.regions)
    if not files:
        p.error("no region files found")

    fallback = args.fallback_cohort or "unassigned"
    assignments = []
    for fn in files:
        sid = sample_id_from_path(fn)
        vec = sample_vector(read_regions(fn), windows)
        name, dist = assign(vec, cent, names, args.max_distance)
        assignments.append((sid, name or fallback, dist))

    with open(args.out, "w") as fo:
        fo.write("sample\tcohort\n")
        for sid, coh, _ in assignments:
            fo.write(f"{sid}\t{coh}\n")
    if args.out_distances:
        with open(args.out_distances, "w") as fo:
            fo.write("sample\tcohort\tdistance\n")
            for sid, coh, dist in assignments:
                fo.write(f"{sid}\t{coh}\t{dist:.4f}\n")

    from collections import Counter
    tally = Counter(coh for _, coh, _ in assignments)
    print(f"cluster_match: {len(assignments)} samples -> "
          + ", ".join(f"{k}={v}" for k, v in sorted(tally.items())), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
