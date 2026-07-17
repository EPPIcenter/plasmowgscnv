#!/usr/bin/env python
"""De-novo breakpoint exploration over a CNV window -- propose/qualify a tandem junction.

Unlike ``pf_cnv.faceaway`` (which TESTS known breakpoints from the TSV), this explores an
amplicon whose junction is NOT yet in the catalog. It answers three questions used to add the
Uganda CRT ``CRT_dup_6`` documentation row, and is kept for the split-read refinement step:

  everted   -- harvest ALL everted / faceaway-oriented pairs across a window and cluster their
               (left, right) positions. A real tandem junction => a tight, reciprocal cluster
               whose apparent insert ~ amplicon size; a phi29 sWGA chimera => smeared /
               non-reciprocal / degraded MAPQ. Binned by MAPQ so the two are distinguishable.
  junction  -- list everted pairs whose reverse read sits near an expected LEFT bp OR whose
               forward mate sits near an expected RIGHT bp, and compare everted density in the
               target window vs a matched control window (enrichment above sWGA background).
  coverage  -- spike-robust BLOCK-MEDIAN coverage ratio over user-defined segments (normalised
               to a flanking baseline). This is what locates the sustained left/right edge when
               500 bp bins are too noisy (sWGA hyperamplification). Ruled COX4/~390k out and
               placed the CRT_dup_6 left edge at SCO1/~399k.

Everted signature (MalariaGEN's, for the left read of a tandem junction):
    is_reverse & not mate_is_reverse & pos < mpos
The reverse read's pos clusters just right of the LEFT bp; its forward mate's mpos clusters
just left of the RIGHT bp.

Usage:
  breakpoint_explore.py everted  --bam A.bam [B.bam ...] --chrom Pf3D7_07_v3 --region 380000-475000
  breakpoint_explore.py junction --bam A.bam [...] --chrom Pf3D7_07_v3 --region 380000-475000 \
                                 --control 150000-245000 --left 397000-401000 --right 440000-444000
  breakpoint_explore.py coverage --bam A.bam [...] --chrom Pf3D7_07_v3 --baseline 250000-350000 \
                                 --segment 390000-399000:COX4-SCO1 --segment 399000-410000:SCO1-CRT ...
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict

import numpy as np
import pysam


def _span(s: str) -> tuple[int, int]:
    lo, hi = s.split("-")
    return int(lo), int(hi)


def _sid(bam: str) -> str:
    return bam.split("/")[-1].split(".")[0]


def _harvest_everted(af, chrom, lo, hi):
    """Everted / faceaway pairs (pos<mpos, read reverse, mate forward) in [lo, hi)."""
    out = []
    for x in af.fetch(chrom, lo, hi):
        if x.is_unmapped or x.is_secondary or x.is_supplementary or x.is_duplicate:
            continue
        if not x.is_paired or x.mate_is_unmapped:
            continue
        if x.next_reference_id != x.reference_id:
            continue
        if x.is_reverse and (not x.mate_is_reverse) and x.pos < x.mpos:
            out.append((x.pos, x.mpos, x.mapping_quality))
    return out


def cmd_everted(args):
    lo, hi = _span(args.region)
    bin_ = args.bin
    for bam in args.bam:
        af = pysam.AlignmentFile(bam, "rb")
        n_reads = af.count(args.chrom, lo, hi)
        ev = _harvest_everted(af, args.chrom, lo, hi)
        af.close()
        span = [e for e in ev if e[1] - e[0] >= args.min_insert]
        hq = [e for e in span if e[2] >= args.min_mapq]
        print(f"### {_sid(bam)}  reads={n_reads}  everted_all={len(ev)}  "
              f"span>={args.min_insert}={len(span)}  mapq>={args.min_mapq}={len(hq)}")
        combo = defaultdict(list)
        for pos, mpos, mq in hq:
            combo[((pos // bin_) * bin_, (mpos // bin_) * bin_)].append(mq)
        for (lb, rb), mqs in sorted(combo.items(), key=lambda kv: -len(kv[1]))[:8]:
            m = sorted(mqs)
            print(f"    left~{lb:>7} right~{rb:>7} span={rb-lb:>6} n={len(mqs):>4} "
                  f"medMAPQ={m[len(m)//2]:>3} minMAPQ={m[0]:>3}")


def cmd_junction(args):
    lo, hi = _span(args.region)
    clo, chi = _span(args.control)
    lbp, rbp = _span(args.left), _span(args.right)
    for bam in args.bam:
        af = pysam.AlignmentFile(bam, "rb")
        tgt = [e for e in _harvest_everted(af, args.chrom, lo, hi) if e[1] - e[0] >= args.min_insert]
        ctl = [e for e in _harvest_everted(af, args.chrom, clo, chi) if e[1] - e[0] >= args.min_insert]
        af.close()
        enr = len(tgt) / max(1, len(ctl))
        print(f"### {_sid(bam)}  everted(span>={args.min_insert}): target={len(tgt)} "
              f"control={len(ctl)} enrichment={enr:.1f}x")
        cand = [e for e in tgt if (lbp[0] <= e[0] <= lbp[1]) or (rbp[0] <= e[1] <= rbp[1])]
        for pos, mpos, mq in sorted(cand):
            tl = "L*" if lbp[0] <= pos <= lbp[1] else "  "
            tr = "R*" if rbp[0] <= mpos <= rbp[1] else "  "
            print(f"    left={pos:>7}{tl} right={mpos:>7}{tr} span={mpos-pos:>6} mapq={mq}")


def cmd_coverage(args):
    blo, bhi = _span(args.baseline)
    segs = []
    for s in args.segment:
        rng, _, label = s.partition(":")
        lo, hi = _span(rng)
        segs.append((label or rng, lo, hi))
    bin_ = args.bin
    for bam in args.bam:
        af = pysam.AlignmentFile(bam, "rb")

        def blk(lo, hi):
            d = [np.sum(af.count_coverage(args.chrom, s, s + bin_, quality_threshold=0)) / bin_
                 for s in range(lo, hi, bin_)]
            return np.array(d)

        base = np.median(blk(blo, bhi)) or 1.0
        print(f"### {_sid(bam)}  baseline_depth={base:.0f}")
        for label, lo, hi in segs:
            r = np.median(blk(lo, hi)) / base
            print(f"    {label:<26} ratio={r:4.2f} {'#' * int(r * 10)}")
        af.close()


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--bam", nargs="+", required=True, help="one or more indexed BAMs")
    common.add_argument("--chrom", required=True)
    common.add_argument("--min-insert", type=int, default=4000, dest="min_insert")

    pe = sub.add_parser("everted", parents=[common], help="cluster everted pairs de novo")
    pe.add_argument("--region", required=True, help="LO-HI scan window")
    pe.add_argument("--bin", type=int, default=500)
    pe.add_argument("--min-mapq", type=int, default=20, dest="min_mapq")
    pe.set_defaults(func=cmd_everted)

    pj = sub.add_parser("junction", parents=[common], help="junction candidates vs background")
    pj.add_argument("--region", required=True)
    pj.add_argument("--control", required=True, help="matched CNV-free LO-HI window")
    pj.add_argument("--left", required=True, help="expected LEFT bp neighbourhood LO-HI")
    pj.add_argument("--right", required=True, help="expected RIGHT bp neighbourhood LO-HI")
    pj.set_defaults(func=cmd_junction)

    pc = sub.add_parser("coverage", parents=[common], help="block-median coverage ratios")
    pc.add_argument("--baseline", required=True, help="flanking non-amplified LO-HI")
    pc.add_argument("--segment", action="append", required=True,
                    help="LO-HI[:label]; repeatable")
    pc.add_argument("--bin", type=int, default=1000)
    pc.set_defaults(func=cmd_coverage)

    args = p.parse_args(argv)
    args.func(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
