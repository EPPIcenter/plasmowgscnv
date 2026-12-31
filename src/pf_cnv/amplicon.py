"""Amplicon-region scoring -- rank candidate amplicon structures per target gene by coverage.

For each sample and target gene, score every curated candidate amplicon (a breakpoint-defined span
from ``breakpoints_tandem.onebased.tsv``, use=1) by how much of the span is elevated over a flanking
control on the same contig. The primary score is the elevation fraction -- the fraction of the span's
dCR bins above ``elevation_ratio`` x control -- because "how much of the candidate is elevated"
distinguishes structures (a 100%-elevated span is a better fit than an 80%-elevated one). The median
ratio (magnitude) is reported secondarily. Candidates are ranked per (sample, target_gene).

Control = median dCR over the contig's bins outside the padded union of all candidate spans on that
contig (haploid ref -> ~1.0). Output is long-format ``amplicon_scores.tsv`` -- one row per (sample,
target_gene, candidate), rank 1 = best fit.
"""

from __future__ import annotations
from pf_cnv.coords import interval0

import argparse
import csv
import statistics as st
import sys
from pathlib import Path


def read_dcr(fn: str | Path) -> dict[str, list[tuple[int, int, float]]]:
    """chrom -> [(start, end, dcr)] from a PostprocessGermlineCNVCalls dCR.tsv."""
    out: dict[str, list[tuple[int, int, float]]] = {}
    with open(fn) as fh:
        for line in fh:
            if line[0] == "@" or line.startswith("CONTIG"):
                continue
            c, a, b, v = line.split()
            out.setdefault(c, []).append((int(a), int(b), float(v)))
    return out


def read_candidates(tandem_fn: str | Path, dtd_fn: str | Path | None = None) -> list[dict]:
    """Curated candidate amplicons (use=1). Span = first breakpoint start -> last breakpoint end."""
    cands: list[dict] = []
    with open(tandem_fn, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("use", "1") != "1":
                continue
            cands.append({"target_gene": r["target_gene"], "chrom": r["chrom"],
                          "id": r["breakpoint_id"], "name": r["breakpoint_name"],
                          "start": int(r["first_breakpoint_start"]), "end": int(r["second_breakpoint_end"])})
    if dtd_fn and Path(dtd_fn).exists():
        with open(dtd_fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("use", "1") != "1":
                    continue
                cands.append({"target_gene": r["target_gene"], "chrom": r["chrom"],
                              "id": r["breakpoint_id"], "name": r["breakpoint_name"],
                              "start": int(r["first_breakpoint_start"]), "end": int(r["fourth_breakpoint_end"])})
    return cands


def _median(xs: list[float], default: float = 1.0) -> float:
    return st.median(xs) if xs else default


def score_sample(dcr: dict[str, list[tuple[int, int, float]]], cands: list[dict],
                 elevation_ratio: float = 1.5, control_pad: int = 20000,
                 ef_tie_tol: float = 0.05) -> list[dict]:
    """Return per-candidate score rows for one sample, ranked per target_gene (rank 1 = best).

    Ranking: primary is elevation_fraction, but candidates within ``ef_tie_tol`` of each other are
    treated as tied and the longest wins: a shorter amplicon contained inside a longer elevated one is
    also ~fully elevated, so the longer one is the better description. Remaining ties go to the exact
    elevation_fraction, then the amplicon ratio.
    """
    # per-contig control: median dCR over bins outside the padded union of that contig's candidate spans
    spans_by_contig: dict[str, list[tuple[int, int]]] = {}
    for c in cands:
        spans_by_contig.setdefault(c["chrom"], []).append((c["start"] - control_pad, c["end"] + control_pad))
    control: dict[str, float] = {}
    for chrom, bins in dcr.items():
        excl = spans_by_contig.get(chrom, [])
        outside = [v for a, b, v in bins if not any(s <= a and b <= e for s, e in excl)]
        control[chrom] = _median(outside) if outside else 1.0
        if control[chrom] <= 0:
            control[chrom] = 1.0

    rows: list[dict] = []
    for c in cands:
        ctrl = control.get(c["chrom"], 1.0)
        span = [v for a, b, v in dcr.get(c["chrom"], []) if a >= c["start"] and b <= c["end"]]
        if not span:
            continue
        elev_frac = sum(1 for v in span if v / ctrl > elevation_ratio) / len(span)
        amp_ratio = _median(span) / ctrl
        rows.append({**c, "span_bp": c["end"] - c["start"], "n_bins": len(span),
                     "control_dcr": ctrl, "elevation_fraction": elev_frac, "amplicon_ratio": amp_ratio})

    # rank per target_gene: elevation_fraction (banded by ef_tie_tol so near-ties group), then the
    # longest span, then exact elevation_fraction, then amplicon_ratio -- all descending.
    by_gene: dict[str, list[dict]] = {}
    for r in rows:
        by_gene.setdefault(r["target_gene"], []).append(r)
    tol = ef_tie_tol if ef_tie_tol > 0 else 1e-9
    for grp in by_gene.values():
        grp.sort(key=lambda r: (round(r["elevation_fraction"] / tol), r["span_bp"],
                                r["elevation_fraction"], r["amplicon_ratio"]), reverse=True)
        for i, r in enumerate(grp, 1):
            r["rank"] = i
    return rows


SCORE_COLUMNS = ["sample", "target_gene", "breakpoint_id", "breakpoint_name", "chrom", "start", "end",
                 "span_bp", "n_bins", "control_dcr", "elevation_fraction", "amplicon_ratio", "rank"]


def write_scores(out_fn: str | Path, sample: str, rows: list[dict]) -> None:
    """Write score_sample() rows as amplicon_scores.tsv.

    Candidates carry the breakpoint asset's 1-based inclusive span. The report is 0-based half-open,
    with span_bp recomputed so that it equals `end - start`.
    """
    with open(out_fn, "w") as fo:
        fo.write("\t".join(SCORE_COLUMNS) + "\n")
        for r in sorted(rows, key=lambda r: (r["target_gene"], r["rank"])):
            start, end = interval0(r["start"], r["end"])
            row = {**r, "sample": sample, "breakpoint_id": r["id"], "breakpoint_name": r["name"],
                   "start": start, "end": end, "span_bp": end - start}
            fo.write("\t".join(_fmt(row[c]) for c in SCORE_COLUMNS) + "\n")


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True)
    p.add_argument("--dcr", required=True)
    p.add_argument("--breakpoints-tandem", required=True)
    p.add_argument("--breakpoints-dtd")
    p.add_argument("--elevation-ratio", type=float, default=1.5,
                   help="a dCR bin counts as 'elevated' above this x control (default 1.5 ~ CN>=2)")
    p.add_argument("--control-pad", type=int, default=20000,
                   help="pad candidate spans by this before excluding them from the control baseline")
    p.add_argument("--ef-tie-tol", type=float, default=0.05,
                   help="candidates within this elevation-fraction of each other tie -> longest wins")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    dcr = read_dcr(args.dcr)
    cands = read_candidates(args.breakpoints_tandem, args.breakpoints_dtd)
    rows = score_sample(dcr, cands, args.elevation_ratio, args.control_pad, args.ef_tie_tol)

    write_scores(args.out, args.sample, rows)
    print(f"amplicon: {args.sample} scored {len(rows)} candidates -> {args.out}", file=sys.stderr)
    return 0


def _fmt(x) -> str:
    if isinstance(x, float):
        return f"{x:.4f}"
    return str(x)


if __name__ == "__main__":
    raise SystemExit(main())
