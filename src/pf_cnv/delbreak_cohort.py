"""Re-score delbreak's chr11/chr5 duplication mechanism against a same-prep cohort reference.

`pf_cnv.delbreak` works one BAM at a time and compares a duplication window to a baseline
window *within the same sample*. That is correct for WGS but fails on sWGA: matched lab-strain
pairs (same DNA, both preps) show the chr11 post-paralogy ratio falling from 1.737 to 0.82 for
HB3, well under `dup_frac`, because sWGA's dispersion (~0.93 vs ~0.21 in log2) swamps a 1 log2
gain. The duplication has not gone away -- HB3-sWGA is still the highest of its sWGA peers -- it
is only invisible against an absolute threshold set on cleaner data.

So this step reads the per-sample tables, establishes what a ONE-copy chr11 window looks like in
each prep group (the median ratio among samples whose hrp3 window is NOT depleted, i.e. that
cannot be carrying a 13-11++ event), and re-expresses each sample's ratio relative to that.

It never re-reads BAMs and never overrides a call the per-sample step already confirmed -- it can
only rescue `indeterminate_no_mechanism`, which is the state sWGA drives true deletions into.
"""

from __future__ import annotations

import argparse
import csv
import glob
import statistics
import sys
from pathlib import Path

_CONFIRMED = {"Chromosome 11 recombination", "Chromosome 5 recombination", "Telomere healing"}


def _glob(spec: str) -> list[str]:
    p = Path(spec)
    if p.is_dir():
        return sorted(str(x) for x in p.glob("*.delbreak.tsv"))
    if any(c in spec for c in "*?["):
        return sorted(glob.glob(spec))
    return [spec]


def read_rows(spec: str) -> list[dict]:
    rows = []
    for fn in _glob(spec):
        with open(fn, newline="") as fh:
            rows.extend(csv.DictReader(fh, delimiter="\t"))
    return rows


def read_manifest(fn: str | None) -> dict[str, str]:
    if not fn:
        return {}
    out = {}
    with open(fn, newline="") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        sc, cc = ix.get("sample", 0), ix.get("cohort", 1)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(sc, cc):
                out[f[sc]] = f[cc]
    return out


def cohort_reference(rows, groups, gene: str, ratio_col: str, cov_col: str,
                     min_covered_frac: float, del_frac: float) -> dict[str, float]:
    """Median duplication ratio among samples that CANNOT be carrying the event.

    Restricted to hrp3-intact samples (del_ratio >= del_frac): a carrier's own chr11 is
    duplicated, so including carriers would inflate the very reference they are scored against.
    """
    acc: dict[str, list[float]] = {}
    for r in rows:
        if r["gene"] != gene:
            continue
        try:
            cov, ratio, delr = float(r[cov_col]), float(r[ratio_col]), float(r["chr13_del_ratio"])
        except (KeyError, ValueError):
            continue
        if cov < min_covered_frac or delr < del_frac:
            continue
        acc.setdefault(groups.get(r["sample"], "all"), []).append(ratio)
    return {g: statistics.median(v) for g, v in acc.items() if len(v) >= 3}


def rescore(rows, groups, ref, *, rel_dup_frac: float, min_covered_frac: float,
            del_frac: float, paralog_label: str) -> list[dict]:
    out = []
    for r in rows:
        r = dict(r)
        r["chr11_cohort_ref"] = ""
        r["chr11_rel_ratio"] = ""
        r["rescored"] = "0"
        g = groups.get(r["sample"], "all")
        if r["gene"] == "hrp3" and g in ref and ref[g] > 0:
            try:
                cov, ratio = float(r["chr11_covered_frac"]), float(r["chr11_dup_ratio"])
                delr = float(r["chr13_del_ratio"])
            except (KeyError, ValueError):
                out.append(r)
                continue
            rel = ratio / ref[g]
            r["chr11_cohort_ref"] = f"{ref[g]:.3f}"
            r["chr11_rel_ratio"] = f"{rel:.3f}"
            # only ever promotes an indeterminate; never demotes a confirmed call
            if (r.get("call_status") == "indeterminate_no_mechanism"
                    and cov >= min_covered_frac and delr < del_frac and rel >= rel_dup_frac):
                r["deletion_present"] = "True"
                r["deletion_type"] = "Chromosome 11 recombination"
                r["call_status"] = "deletion"
                r["breakpoint_region"] = f"within paralog {paralog_label} (cohort-relative chr11)"
                r["rescored"] = "1"
        out.append(r)
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--delbreak", required=True, help="dir, glob, or file of *.delbreak.tsv")
    p.add_argument("--cohort-manifest",
                   help="sample<TAB>cohort. Without it every sample is one group, which is only "
                        "right when the whole run shares a library prep.")
    p.add_argument("--rel-dup-frac", type=float, default=1.5,
                   help="chr11 ratio relative to the cohort's one-copy level needed to confirm")
    p.add_argument("--min-covered-frac", type=float, default=0.5)
    p.add_argument("--del-frac", type=float, default=0.15)
    p.add_argument("--paralog-label", default="Pf3D7_13_v3:2792023-2807386")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    rows = read_rows(args.delbreak)
    if not rows:
        print("delbreak_cohort: no input rows", file=sys.stderr)
        return 1
    groups = read_manifest(args.cohort_manifest)
    ref = cohort_reference(rows, groups, "hrp3", "chr11_dup_ratio", "chr11_covered_frac",
                           args.min_covered_frac, args.del_frac)
    for g, v in sorted(ref.items()):
        print(f"delbreak_cohort: group {g}: one-copy chr11 reference = {v:.3f}", file=sys.stderr)
    if not ref:
        print("delbreak_cohort: no group had >=3 scorable hrp3-intact samples -- "
              "emitting input unchanged", file=sys.stderr)

    out = rescore(rows, groups, ref, rel_dup_frac=args.rel_dup_frac,
                  min_covered_frac=args.min_covered_frac, del_frac=args.del_frac,
                  paralog_label=args.paralog_label)
    cols = list(rows[0].keys()) + ["chr11_cohort_ref", "chr11_rel_ratio", "rescored"]
    with open(args.out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in out:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    n = sum(1 for r in out if r["rescored"] == "1")
    print(f"delbreak_cohort: {len(out)} rows, {n} rescued by cohort-relative chr11 -> {args.out}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
