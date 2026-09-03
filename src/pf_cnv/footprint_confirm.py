"""Targeted coverage confirmation for de-novo everted junction candidates.

`evertedscan` finds junctions from read pairs alone. This asks the independent question a read-pair
caller cannot: **does coverage agree?** A tandem duplication must ELEVATE coverage across its span,
so a candidate with no elevation is mismapping however clean its pairs look.

Why this exists as its own step rather than a covscan re-run: discovery already consumes covscan's
blocks, so feeding candidates back into covscan is a DAG cycle. This consumes the per-sample
mosdepth COVERAGE the same run already produced, so there is no cycle and no second pass.

What it measures, and why -- every one of these was learned by getting it wrong first on the
2,204-sample cohort:

* **Cohort percentile, not flank ratio.** The two most exciting-looking candidates (chr12 near
  AP2-G) had flank ratios of 5.7x and 6.2x yet sat at only the 85-90th cohort percentile: the locus
  is high in hundreds of samples, so it is a LOCUS effect, not a sample event. A flank ratio alone
  is actively misleading in uneven libraries.
* **A contiguous plateau, not a spike.** Three independent carriers of the curated `PfMDR1_dup_2`
  junction give the same modest, contiguous 2-3x profile. A candidate scoring cr 5.4 on one window
  with 0.9 and 3.2 either side is a spike, not a duplication.
* **Median over small windows, not a mean over big ones.** The same locus read cr 5.4 as a 10 kb
  MEAN and 1.05 as a 500 bp MEDIAN -- the mean was tracking one narrow spike.

Nothing here changes a call. It writes a verdict column beside the candidate so a reader can
discount it (which is the usual outcome: 9 of 11 pass-quality candidates failed).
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

    The genome median is taken over EVERY window, so it is a whole-genome normaliser rather than a
    local one -- a local baseline cannot tell "this sample is duplicated here" from "this locus is
    high in everyone", which is the distinction that matters.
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
    """A duplication is a CONTIGUOUS elevation that is also unusual FOR THIS COHORT."""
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
                   help="percentile among all samples at the SAME windows (default 99) -- this is "
                        "what separates a sample event from a locus that is high in everyone")
    p.add_argument("--min-plateau", type=int, default=2,
                   help="contiguous windows over --min-cr required (default 2): rejects spikes")
    p.add_argument("--only-novel", action="store_true",
                   help="confirm only novelty=novel rows (the ones needing follow-up)")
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
