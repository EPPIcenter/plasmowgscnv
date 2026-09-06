#!/usr/bin/env python3
"""Build assets/covscan_artifact_blacklist.bed from per-cohort covscan discovery runs.

THE TEST IS CROSS-COHORT RECURRENCE AT A STABLE CARRIER FRACTION, and it is the only candidate-level
discriminator that works. Signal strength does not: median carrier z runs 6.8-8.4 at known loci
against 6.1-7.9 at novel candidates, and on the global cohort the novel ones score HIGHER. The
strongest candidates in the control cohort are novel deletions (median z 21.5, 18.4) well above
MDR1 (10.2). Ranking on cleanliness would promote exactly the wrong things.

What does work is that a real segregating polymorphism VARIES BY POPULATION. A locus that holds the
same carrier fraction across a Ugandan sWGA cohort, a Cambodia-heavy global set and a mixed control
set is not segregating -- it is the reference mis-mapping the same way every time.

Usage:
    build_covscan_blacklist.py --discovered ctrl=ctrl_discovered.tsv \\
                               --discovered hrp=hrp_discovered.tsv \\
                               --discovered global=glob_discovered.tsv \\
                               --out assets/covscan_artifact_blacklist.bed

Deliberately NOT included: paralog overlap. `n_paralog_genes` is a per-run hint (48% of novel
candidates overlap a paralog against 9% of catalogued loci), but a real event can sit next to a
paralog -- MDR1, plasmepsin2 and CRT each overlap zero, yet blacklisting on paralogy alone would be
a filter on proximity rather than on evidence. It stays annotation.
"""
from __future__ import annotations

import argparse
import collections
import csv
import sys


def load(fn: str) -> list[dict]:
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def overlaps(a: dict, b: dict, tol: int) -> bool:
    """Same direction and reciprocally close bounds -- the same locus rediscovered, not a neighbour."""
    if a["direction"] != b["direction"] or a["chrom"] != b["chrom"]:
        return False
    return (abs(int(a["start"]) - int(b["start"])) <= tol
            and abs(int(a["end"]) - int(b["end"])) <= tol)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--discovered", action="append", required=True, metavar="NAME=FILE",
                   help="cohort label = its covscan_discovered.tsv (repeatable). Cohorts must be "
                        "INDEPENDENT -- different populations and ideally different library preps; "
                        "two runs of the same samples prove nothing.")
    p.add_argument("--min-cohorts", type=int, default=0,
                   help="recur in at least this many cohorts (default: all of them)")
    p.add_argument("--match-tol", type=int, default=15000,
                   help="bp tolerance when matching the same locus across cohorts")
    p.add_argument("--max-frac-spread", type=float, default=0.10,
                   help="max (highest - lowest) carrier fraction across cohorts. A REAL locus "
                        "varies by population; this is the stability test, and it is what "
                        "separates an artifact from a genuinely widespread variant.")
    p.add_argument("--pad", type=int, default=0, help="bp padding on each emitted interval")
    p.add_argument("--exclude", default="assets/covscan_blacklist_curated_exclusions.bed",
                   help="BED of loci the recurrence rule would blacklist but which must stay "
                        "visible (col 4 = why). The rule cannot separate a mapping artifact from a "
                        "globally common polymorphism -- both hold their frequency across "
                        "populations -- and breakpoint spread cannot break the tie either, since "
                        "MAD is tight for an artifact AND for a single ancestral polymorphism. "
                        "The tie is broken on gene content, by hand, in this file.")
    p.add_argument("--call-regions", default="assets/call_regions.onebased.tsv",
                   help="REFUSE to blacklist anything overlapping a catalogued call region. This "
                        "guard is the point: a blacklist that can silence MDR1 or hrp3 is worse "
                        "than no blacklist. Pass an empty string only if you know why.")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    cohorts = {}
    for spec in args.discovered:
        if "=" not in spec:
            p.error(f"--discovered wants NAME=FILE, got {spec!r}")
        name, fn = spec.split("=", 1)
        cohorts[name] = load(fn)
    need = args.min_cohorts or len(cohorts)
    if len(cohorts) < 2:
        p.error("cross-cohort recurrence needs at least 2 cohorts; one cohort proves nothing")
    if need > len(cohorts):
        p.error(f"--min-cohorts {need} exceeds the {len(cohorts)} cohorts given")

    # EVERY candidate in EVERY cohort is a potential anchor. Anchoring on one cohort only would
    # let that cohort veto: with --min-cohorts below the total, a locus absent from the anchor
    # could never be emitted however many others carry it. That is not hypothetical -- the Uganda
    # cohort (374, all-sWGA, noisy) misses loci the other three agree on, and anchoring there
    # silently cut the blacklist from 5 regions to 2.
    kept: list[tuple] = []
    for anchor_name, anchor in cohorts.items():
        rest = {k: v for k, v in cohorts.items() if k != anchor_name}
        for cand in anchor:
            hits = {anchor_name: cand}
            for cname, rows in rest.items():
                m = next((r for r in rows if overlaps(cand, r, args.match_tol)), None)
                if m:
                    hits[cname] = m
            if len(hits) < need:
                continue
            fracs = {k: float(v["carrier_fraction"]) for k, v in hits.items()}
            spread = max(fracs.values()) - min(fracs.values())
            if spread > args.max_frac_spread:
                print(f"  skip {cand['chrom']}:{cand['start']}-{cand['end']} "
                      f"{cand['direction']} -- recurs in {len(hits)} but carrier fraction spreads "
                      f"{spread:.3f} ({', '.join(f'{k} {v:.2f}' for k, v in sorted(fracs.items()))})"
                      f" -- population variation, not an artifact", file=sys.stderr)
                continue
            starts = [int(v["start"]) for v in hits.values()]
            ends = [int(v["end"]) for v in hits.values()]
            npar = max(int(v.get("n_paralog_genes") or 0) for v in hits.values())
            reason = (f"recurrent_{len(hits)}of{len(cohorts)}cohort_{cand['direction']};"
                      f"frac={','.join(f'{k}:{v:.2f}' for k, v in sorted(fracs.items()))};"
                      f"paralog_genes={npar}")
            kept.append((cand["chrom"], min(starts) - args.pad, max(ends) + args.pad, reason))

    # Merge overlapping intervals. The same artifact is rediscovered at slightly shifted bounds in
    # each cohort, and anchoring on one cohort emits one row per anchor candidate -- so without
    # this the BED carries near-duplicates of one locus.
    kept.sort(key=lambda r: (r[0], r[1]))
    merged: list[list] = []
    for chrom, s, e, reason in kept:
        if merged and merged[-1][0] == chrom and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
            if reason not in merged[-1][3]:
                merged[-1][3].append(reason)
        else:
            merged.append([chrom, s, e, [reason]])

    # Curated exemptions, applied before the call-region guard.
    if args.exclude:
        try:
            ex = []
            for line in open(args.exclude):
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                ex.append((f[0], int(f[1]), int(f[2]), f[3] if len(f) > 3 else ""))
        except FileNotFoundError:
            ex = []
            print(f"  note: no exclusions file at {args.exclude}", file=sys.stderr)
        keep = []
        for chrom, s, e, reasons in merged:
            hit = [why for c, a, b, why in ex if c == chrom and b > s and a < e]
            if hit:
                print(f"  EXEMPT {chrom}:{s}-{e} -- {hit[0]}", file=sys.stderr)
                continue
            keep.append([chrom, s, e, reasons])
        merged = keep

    # The guard. A real locus must never be silenced by this file.
    if args.call_regions:
        regions = []
        with open(args.call_regions) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                regions.append((r["chrom"], int(r["call_start"]), int(r["call_end"]), r["gene"]))
        safe = []
        for chrom, s, e, reasons in merged:
            clash = [g for c, a, b, g in regions if c == chrom and b > s and a < e]
            if clash:
                print(f"  REFUSED {chrom}:{s}-{e} -- overlaps call region(s) "
                      f"{', '.join(clash)}. A recurrent signal AT a known locus is not an "
                      f"artifact by default; investigate it rather than blacklisting it.",
                      file=sys.stderr)
                continue
            safe.append([chrom, s, e, reasons])
        merged = safe

    with open(args.out, "w") as fo:
        fo.write(f"# covscan artifact blacklist -- built by bin/build_covscan_blacklist.py\n")
        fo.write(f"# cohorts: {', '.join(f'{k} (n={len(v)} candidates)' for k, v in cohorts.items())}\n")
        fo.write(f"# rule: recurs in >={need} cohorts within {args.match_tol} bp, carrier fraction "
                 f"spreading <= {args.max_frac_spread}\n")
        fo.write("# col4 = reason: which cohorts, their carrier fractions, paralog gene overlap\n")
        for chrom, s, e, reasons in merged:
            fo.write(f"{chrom}\t{max(s, 0)}\t{e}\t{'|'.join(reasons)}\n")
    print(f"covscan blacklist: {len(merged)} locus/loci recurring in >={need} of "
          f"{len(cohorts)} cohorts -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
