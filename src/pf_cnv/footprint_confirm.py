"""Targeted coverage confirmation for de-novo everted junction candidates.

`evertedscan` finds junctions from read pairs alone. This checks whether coverage agrees: a tandem
duplication raises coverage across its span, so a candidate with no elevation is likely mismapping.

It reads the per-sample mosdepth coverage directly. Feeding candidates back into covscan would make
the workflow graph cyclic, because evertedscan consumes covscan's blocks.

What it measures:

* Cohort percentile, not flank ratio. A locus that is high in many samples has a high flank ratio
  too, but that is a property of the locus, not of the sample.
* A contiguous run of elevated windows, so that a single spike does not pass as a duplication.
* The median over small windows, because a mean over large ones follows a narrow spike.

It writes a verdict beside each candidate and changes no call.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import statistics
import sys
from pathlib import Path


def _open(fn):
    return gzip.open(fn, "rt") if str(fn).endswith(".gz") else open(fn)


def sample_name(path: str, suffix: str = ".regions.bed.gz") -> str:
    n = Path(path).name
    return n[: -len(suffix)] if n.endswith(suffix) else Path(path).stem


def load_windows(path: str, wanted: dict[str, list[tuple[int, int]]], flank: int):
    """Return (genome_median_depth, {(chrom, start): depth}) for the windows near any candidate.

    The median is taken over every window in the genome. A local baseline would hide the difference
    between "duplicated in this sample" and "high in every sample".
    """
    alld: list[float] = []
    keep: dict[tuple[str, int], float] = {}
    with _open(path) as fh:
        for line in fh:
            a = line.rstrip("\n").split("\t")
            if len(a) < 4:
                continue
            chrom, s, e = a[0], int(a[1]), int(a[2])
            try:                                  # mosdepth -n regions: last column is the mean
                d = float(a[-1])
            except ValueError:
                continue
            alld.append(d)
            for lo, hi in wanted.get(chrom, ()):
                if e >= lo - flank and s <= hi + flank:
                    keep[(chrom, s)] = d
                    break
    return (statistics.median(alld) if alld else 0.0), keep


def profile(norm: dict, chrom: str, lo: int, hi: int) -> list[tuple[int, float]]:
    return sorted((s, v) for (c, s), v in norm.items() if c == chrom and lo <= s <= hi)


def verdict_for(cr_in: float, pct: float, n_plateau: int, *,
                min_pct: float, min_cr: float, min_plateau: int) -> str:
    """Supported means a contiguous elevation that is also unusual for this cohort."""
    if cr_in >= min_cr and n_plateau >= min_plateau and pct >= min_pct:
        return "supported"
    if cr_in >= min_cr and n_plateau < min_plateau:
        return "spike_not_plateau"
    if cr_in >= min_cr and pct < min_pct:
        return "locus_effect"          # elevated here, but so is much of the cohort
    return "not_elevated"


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--junctions", required=True, help="collated everted_junctions.tsv")
    p.add_argument("--regions", nargs="+", required=True,
                   help="per-sample mosdepth *.regions.bed.gz (covscan's 500 bp pass)")
    p.add_argument("--out", required=True)
    p.add_argument("--flank", type=int, default=20000)
    p.add_argument("--min-cr", type=float, default=1.5,
                   help="in-window copy ratio a duplication must reach (default 1.5)")
    p.add_argument("--min-cohort-pct", type=float, default=99.0,
                   help="percentile among the other samples at the same windows (default 99); "
                        "separates a sample event from a locus that is high in everyone")
    p.add_argument("--min-plateau", type=int, default=2,
                   help="contiguous windows over --min-cr required (default 2): rejects spikes")
    p.add_argument("--only-novel", action="store_true",
                   help="confirm only novelty=novel rows")
    a = p.parse_args(argv)

    with open(a.junctions, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r.get("discovery_call") == "1"
                and (not a.only_novel or r.get("novelty") == "novel")]
    if not rows:
        Path(a.out).write_text("sample\tchrom\tleft\tright\tcr_in\tcohort_pct\tn_plateau\t"
                               "footprint_verdict\tprofile\n")
        print("footprint_confirm: no candidates to confirm", file=sys.stderr)
        return 0

    wanted: dict[str, list[tuple[int, int]]] = {}
    for r in rows:
        wanted.setdefault(r["chrom"], []).append((int(r["left_start"]), int(r["right_end"])))

    norm: dict[str, dict] = {}
    for path in a.regions:
        med, keep = load_windows(path, wanted, a.flank)
        if med:
            norm[sample_name(path)] = {k: v / med for k, v in keep.items()}
    print(f"footprint_confirm: normalised {len(norm)} sample(s)", file=sys.stderr)

    out = []
    for r in rows:
        smp, chrom = r["sample"], r["chrom"]
        lo, hi = int(r["left_start"]), int(r["right_end"])
        mine = norm.get(smp, {})
        inw = [v for _, v in profile(mine, chrom, lo, hi)]
        if not inw:
            out.append((smp, chrom, lo, hi, "", "", "", "no_coverage", ""))
            continue
        cr = statistics.median(inw)
        run = best = 0
        for v in inw:
            run = run + 1 if v >= a.min_cr else 0
            best = max(best, run)
        coh = []
        for s2, w in norm.items():
            if s2 == smp:
                continue
            v = [x for _, x in profile(w, chrom, lo, hi)]
            if v:
                coh.append(statistics.median(v))
        pct = 100.0 * sum(1 for v in coh if v < cr) / len(coh) if coh else float("nan")
        vd = verdict_for(cr, pct, best, min_pct=a.min_cohort_pct, min_cr=a.min_cr,
                         min_plateau=a.min_plateau)
        out.append((smp, chrom, lo, hi, f"{cr:.3f}", f"{pct:.1f}", best, vd,
                    ",".join(f"{v:.2f}" for v in inw[:40])))

    with open(a.out, "w", newline="") as fo:
        w = csv.writer(fo, delimiter="\t")
        w.writerow(["sample", "chrom", "left", "right", "cr_in", "cohort_pct", "n_plateau",
                    "footprint_verdict", "profile"])
        w.writerows(out)
    from collections import Counter
    tally = Counter(r[7] for r in out)
    print(f"footprint_confirm: {len(out)} candidate(s) -> " +
          ", ".join(f"{k}={v}" for k, v in tally.most_common()) + f" -> {a.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
