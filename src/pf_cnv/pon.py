"""Panel-of-normals recurrence filter for sWGA-noise CNV/SV features.

sWGA (phi29) produces recurrent artifactual calls -- the same spurious segment / breakpoint /
coverage block appears across many samples, including negative controls (e.g. the phantom 372 kb
CRT "duplication" that fired even in negatives). A real event at a drug-resistance locus is
present in only a minority of samples, so a feature recurring in > X% of the cohort is almost
certainly an artifact and is blacklisted.

Input is a long features table (sample, chrom, start, end[, label]) -- e.g. all samples'
gCNV CN!=1 segments, faceaway hits, or naivecov blocks. Overlapping features are merged into
loci across the cohort; each locus' recurrence = (distinct samples with a feature) / total
samples. Loci above the threshold are emitted as a blacklist BED plus a full recurrence table.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def read_features(fn) -> list[tuple[str, str, int, int, str]]:
    out = []
    with open(fn, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            out.append((r["sample"], r["chrom"], int(r["start"]), int(r["end"]),
                        r.get("label", "")))
    return out


def merge_loci(features, pad: int = 0):
    """Merge overlapping (padded) features per contig into loci with their supporting samples."""
    by_chrom: dict[str, list] = {}
    for sample, chrom, s, e, label in features:
        by_chrom.setdefault(chrom, []).append((s, e, sample, label))
    loci = []
    for chrom in sorted(by_chrom):
        items = sorted(by_chrom[chrom])
        cur_s, cur_e = items[0][0] - pad, items[0][1] + pad
        samples = set()
        labels = set()
        for s, e, sample, label in items:
            if s - pad <= cur_e:
                cur_e = max(cur_e, e + pad)
            else:
                loci.append((chrom, cur_s, cur_e, set(samples), set(labels)))
                cur_s, cur_e, samples, labels = s - pad, e + pad, set(), set()
            samples.add(sample)
            if label:
                labels.add(label)
        loci.append((chrom, cur_s, cur_e, set(samples), set(labels)))
    return loci


def score(loci, total_samples: int, threshold: float):
    rows = []
    for chrom, s, e, samples, labels in loci:
        frac = len(samples) / total_samples if total_samples else 0.0
        rows.append({
            "chrom": chrom, "start": max(0, s), "end": e,
            "n_samples": len(samples), "recurrence_frac": round(frac, 4),
            "artifact": frac >= threshold,
            "labels": ",".join(sorted(labels)),
        })
    return rows


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--features", required=True, help="TSV: sample chrom start end [label]")
    p.add_argument("--n-samples", type=int, help="cohort size (default: distinct samples in table)")
    p.add_argument("--threshold", type=float, default=0.5, help="recurrence frac to blacklist")
    p.add_argument("--pad", type=int, default=0, help="merge features within this many bp")
    p.add_argument("--out-recurrence", required=True, help="full recurrence table TSV")
    p.add_argument("--out-blacklist", required=True, help="blacklist BED of artifact loci")
    args = p.parse_args(argv)

    features = read_features(args.features)
    total = args.n_samples or len({f[0] for f in features})
    loci = merge_loci(features, args.pad)
    rows = score(loci, total, args.threshold)

    with open(args.out_recurrence, "w") as fo:
        cols = ["chrom", "start", "end", "n_samples", "recurrence_frac", "artifact", "labels"]
        fo.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda x: -x["recurrence_frac"]):
            fo.write("\t".join(str(r[c]) for c in cols) + "\n")

    n_art = 0
    with open(args.out_blacklist, "w") as fo:
        for r in rows:
            if r["artifact"]:
                n_art += 1
                fo.write(f"{r['chrom']}\t{r['start']}\t{r['end']}\tPON_recurrence={r['recurrence_frac']}\n")

    print(f"pon: {len(rows)} loci over {total} samples; {n_art} blacklisted "
          f"(recurrence >= {args.threshold})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
