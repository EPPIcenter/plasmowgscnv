#!/usr/bin/env python
"""Explore de-novo coverage-bias cluster STRUCTURE (not just a single-threshold cut).

Reads mosdepth ``*.regions.bed.gz`` (core-genome windows) and reports whether the samples
form clear, well-separated clusters or a smooth continuum -- the question that decides whether
training gCNV in separate cohorts is worth it. Reuses pf_cnv.cluster's matrix + normalisation
so the answer matches what the pipeline would do.

Prints, for a range of cluster counts k:
  * ward merge heights with the gap before each -- a big gap = a natural cluster boundary;
  * a "separation" score (gap to next merge / merge height) at each k;
  * cluster sizes.
Optionally cross-tabulates clusters against a per-sample metric TSV (e.g. median dCR) to test
whether the clustering tracks the coverage problem you care about.

Usage:
  cluster_explore.py --regions DIR_OR_GLOB [--metric metric.tsv] [--kmax 8]
  # metric.tsv: two columns "sample<TAB>value", header optional
"""
from __future__ import annotations

import argparse
import glob
import statistics as st
import sys
from pathlib import Path

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import pdist

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from pf_cnv.cluster import build_matrix, normalise  # noqa: E402


def load_metric(fn):
    m = {}
    for i, l in enumerate(open(fn)):
        f = l.rstrip("\n").split("\t")
        if len(f) < 2:
            continue
        try:
            m[f[0]] = float(f[1])
        except ValueError:
            if i == 0:
                continue  # header
    return m


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--regions", nargs="+", required=True, help="dir, glob, or list of *.regions.bed.gz")
    p.add_argument("--linkage", default="ward")
    p.add_argument("--min-callable-frac", type=float, default=0.9)
    p.add_argument("--kmax", type=int, default=8)
    p.add_argument("--metric", help="optional TSV sample<TAB>value to cross-tab against clusters")
    args = p.parse_args(argv)

    files = []
    for r in args.regions:
        pth = Path(r)
        if pth.is_dir():
            files += [str(x) for x in sorted(pth.glob("*.regions.bed.gz"))]
        elif any(c in r for c in "*?["):
            files += sorted(glob.glob(r))
        else:
            files.append(r)
    if not files:
        p.error("no region files found")

    samples, windows, mat = build_matrix(files, args.min_callable_frac, 1.0)
    logrel = normalise(mat)
    dist = pdist(logrel, metric="correlation")
    Z = linkage(dist, method=args.linkage)
    metric = load_metric(args.metric) if args.metric else None

    print(f"samples={len(samples)}  windows={mat.shape[1]}  "
          f"correlation-dist: min={dist.min():.3f} median={np.median(dist):.3f} max={dist.max():.3f}")

    h = Z[:, 2]
    gaps = np.diff(h)
    print("\n=== last merges (height, gap before) -- a large gap => a real boundary below it ===")
    for i in range(max(1, len(h) - args.kmax - 1), len(h)):
        g = h[i] - h[i - 1]
        star = "  <<< largest gaps here mean k = " + str(len(h) - i + 1) if g > 0 else ""
        print(f"  merge {i:>3}: height={h[i]:.3f}  gap=+{g:.3f}{star}")

    # The k with the biggest relative gap is the most defensible cut.
    rel = gaps / h[1:]
    best_i = int(np.argmax(rel[-args.kmax:])) + (len(rel) - args.kmax)
    best_k = len(h) - best_i
    print(f"\n=> most-separated cut: k={best_k} (relative gap {rel[best_i]:.2f}). "
          f"Rule of thumb: relative gap <0.3 => no clear clusters (a continuum).")

    print("\n=== cluster sizes by k" + ("  + metric spread" if metric else "") + " ===")
    for k in range(2, args.kmax + 1):
        lab = fcluster(Z, t=k, criterion="maxclust")
        groups = {}
        for s, l in zip(samples, lab):
            groups.setdefault(l, []).append(s)
        parts = []
        for l in sorted(groups):
            ss = groups[l]
            if metric:
                vs = [metric[s] for s in ss if s in metric]
                mv = f" {min(vs):.2f}-{max(vs):.2f}" if vs else ""
                parts.append(f"c{l}=n{len(ss)}[{mv.strip()}]")
            else:
                parts.append(f"c{l}=n{len(ss)}")
        print(f"  k={k}: " + "  ".join(parts))

    if metric:
        print("\n(If one cluster's metric range still spans the whole spread, the clustering is\n"
              " NOT capturing that metric -- e.g. scattered sWGA amplification is per-sample noise,\n"
              " not a shared bias shape, so bias-clustering can't separate it.)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
