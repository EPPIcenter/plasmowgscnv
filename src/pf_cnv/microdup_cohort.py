#!/usr/bin/env python
"""Cohort stage for sub-kilobase duplications: build the null from likely NEGATIVES, then require
both signals to agree -- with an explicit fallback for when carriers are the majority.

THE PROBLEM THIS IS SHAPED AROUND. The GCH1 promoter duplication runs to ~97% in Malawi and 52-74%
in the PT studies measured here. At that prevalence a cohort-median null IS the duplicated state,
and a normalised caller reports nothing. Measured on covscan at CRT: with no neutral list, carrier z
falls 5.29 -> 1.15 and confident recall 0.67 -> 0.15 as prevalence goes 10% -> 75%, while PRECISION
RISES from 0.88 to 1.00 because there are fewer negatives left to get wrong. Precision alone hides
this failure completely.

THE THREE-WAY DESIGN, and what each part is for.

  1. SEED. `microdup.py` already gave every sample a null-free verdict from its own reads (edge
     steps and junction-spanning reads). The samples it calls `likely_neutral` become the null.
     Nothing about that seeding depends on the cohort, so prevalence cannot poison it.

  2. NULL, PER CLUSTER. Coverage bias is a property of library prep, so the null is built inside
     whole-genome clusters and never across them. That is not a nicety: pooling clusters inflated
     both the apparent noise and z everywhere it was measured, and at CRT the single-copy level
     itself varies 2.8x BETWEEN clusters (0.482 / 1.344 / 0.760), so one cohort-wide baseline would
     be wrong by more than the effect being measured.

  3. FALLBACK, when the neutrals run out. Two ways that happens: too few likely-neutral samples to
     form a stable null, or prevalence so high that the surviving "neutrals" are mostly mislabelled
     carriers. Then the caller stops trusting the neutral set and estimates the baseline as the
     LOWEST MODE of the cohort's own ratio distribution -- see `lowest_mode`. Crucially it then
     reports `baseline_copies_uncertain`, because above ~90% prevalence the lowest mode genuinely IS
     the 2-copy state and nothing in the depth data distinguishes that case. Measured: the mode
     estimator lands within 15% of truth in 87% of draws at 75% prevalence but reads 31% HIGH at
     90-100%. In that regime the junction-read count is the only signal that still means what it
     says, so it becomes the arbiter.

A FINAL CALL NEEDS BOTH the per-sample signal and the cohort z. Either alone was measured to be the
weaker half: the per-sample screen has no sense of what is normal for the locus, and the cohort z is
exactly what prevalence attacks.

AND THE TWO HALVES ARE NOT INTERCHANGEABLE. The per-sample signal alone downgrades to
`dup_tentative`; the cohort z alone downgrades to `ambiguous` and can NEVER reach a dup call. That
asymmetry is measured, not stylistic: on the global 602 cohort a z-only rule promoted 10 samples
with no junction read and no depth step, and it is the exact channel a whole-gene amplification uses
to masquerade as a promoter duplication (its breakpoints fall outside both step windows but inside
the flank, so the steps cancel while the ratio doubles). Depth says "something here is elevated",
which is worth reporting; it does not say "this sub-kb unit is duplicated".
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics as st
import sys
from pathlib import Path

import numpy as np

FALLBACK_MODE = "lowest_mode"
FALLBACK_NEUTRAL = "neutrals"
FALLBACK_FEW_NEUTRALS = "few_neutrals"


def read_manifest(fn: str | Path | None) -> dict[str, str]:
    if not fn:
        return {}
    with open(fn, newline="") as fh:
        return {r["sample"]: r.get("cohort", "all") for r in csv.DictReader(fh, delimiter="\t")}


def read_sample_tables(specs: list[str]) -> list[dict]:
    rows: list[dict] = []
    for s in specs:
        p = Path(s)
        files = sorted(p.glob("*.tsv")) if p.is_dir() else (
            sorted(Path().glob(s)) if any(c in s for c in "*?[") else [p])
        for f in files:
            with open(f, newline="") as fh:
                rows.extend(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        for k in ("ratio", "step_up", "step_down", "inside_depth", "flank_depth"):
            try:
                r[k] = float(r[k])
            except (TypeError, ValueError):
                r[k] = float("nan")
        for k in ("n_junction", "n_clipped_edge"):
            try:
                r[k] = int(r[k])
            except (TypeError, ValueError):
                r[k] = 0
    return rows


def lowest_mode(values, bw: float = 0.18, min_frac: float = 0.35) -> float | None:
    """Lowest local maximum of a KDE on the LOG ratio -- the single-copy level when carriers are
    the majority.

    Copy states are multiplicative in this statistic, so the baseline is the lowest mode and finding
    it needs no truth and no reference set. The two constants are measured, not guessed, and neither
    is free:

      * `bw` 0.18 beats 0.12 and 0.08 at every noisy locus tested (plasmepsin within-15% hit rate
        0.93 / 0.59 / 0.33) and costs nothing at the quiet ones.
      * `min_frac` 0.35 is the ONLY value that holds both ends. Below it a junk low-side shoulder
        wins (CRT scored 0.00 at 0.03); above it the single-copy mode is discarded exactly when it
        is a minority, which is the case this fallback exists for -- MDR1 at 75% prevalence scores
        1.00 / 0.98 / 0.12 / 0.00 at min_frac 0.20 / 0.35 / 0.50 / 0.65. Do not raise it.
    """
    try:
        from scipy.signal import argrelextrema
        from scipy.stats import gaussian_kde
    except ImportError:                                   # pragma: no cover - optional dependency
        return None
    v = np.log(np.asarray([x for x in values if x and x > 0 and math.isfinite(x)], dtype=float))
    if len(v) < 20:
        return None
    if float(np.std(v)) < 1e-9:
        return float(np.exp(v[0]))      # constant input: the KDE is singular, the mode is the value
    kde = gaussian_kde(v, bw_method=bw)
    grid = np.linspace(v.min(), np.quantile(v, 0.995), 512)
    dens = kde(grid)
    peaks = [i for i in argrelextrema(dens, np.greater)[0] if dens[i] >= min_frac * dens.max()]
    return float(np.exp(grid[peaks[0]] if peaks else grid[int(np.argmax(dens))]))


def _mad(xs, floor_frac: float = 0.05) -> float:
    """Robust spread, FLOORED rather than allowed to reach zero.

    A degenerate spread must not silently disable calling. covscan learned the same lesson: where
    the reference samples happen to agree exactly, a zero MAD makes every z infinite or undefined
    and the locus goes quiet with no error. Flooring at a fraction of the level keeps z finite and
    conservative instead.
    """
    if not xs:
        return 0.0
    m = st.median(xs)
    mad = 1.4826 * st.median([abs(x - m) for x in xs]) if len(xs) > 1 else 0.0
    return max(mad, abs(m) * floor_frac)


def score_group(rows: list[dict], *, min_neutrals: int, high_prev: float,
                z_call: float, min_junction: int) -> list[dict]:
    """Score one (cluster, feature) group. Returns the rows with cohort columns filled in."""
    usable = [r for r in rows if r["likely_call"] != "unusable" and math.isfinite(r["ratio"])]
    neutrals = [r for r in usable if r["likely_call"] == "likely_neutral"]
    n_usable, n_neut = len(usable), len(neutrals)
    prev = 1.0 - (n_neut / n_usable) if n_usable else 1.0

    baseline = spread = None
    if n_neut >= min_neutrals and prev < high_prev:
        vals = [r["ratio"] for r in neutrals]
        baseline, spread, source = st.median(vals), _mad(vals), FALLBACK_NEUTRAL
    else:
        baseline = lowest_mode([r["ratio"] for r in usable])
        source = FALLBACK_MODE
        if baseline is not None:
            near = [r["ratio"] for r in usable if 0.7 * baseline <= r["ratio"] <= 1.3 * baseline]
            spread = _mad(near) if len(near) >= 5 else None
        elif neutrals:
            # SMALL-COHORT RESCUE. A group can be too small for the mode estimator (it needs ~20
            # samples) while still holding perfectly good neutrals -- seen on a real 15-sample
            # cluster with 12 neutrals, which fell through to NO baseline at all and left every
            # call resting on junction reads alone. A handful of neutrals beats nothing, so use
            # them and say so; `baseline_copies_uncertain` stays FALSE because these ARE
            # per-sample-verified negatives, unlike a lowest-mode guess.
            vals = [r["ratio"] for r in neutrals]
            baseline, spread, source = st.median(vals), _mad(vals), FALLBACK_FEW_NEUTRALS

    for r in rows:
        r["cohort_n"] = n_usable
        r["n_neutral"] = n_neut
        r["neutral_frac"] = round(n_neut / n_usable, 4) if n_usable else ""
        r["implied_prevalence"] = round(prev, 4) if n_usable else ""
        r["null_source"] = source
        r["baseline_ratio"] = round(baseline, 4) if baseline else ""
        r["baseline_copies_uncertain"] = (source == FALLBACK_MODE)
        if baseline and spread and spread > 0 and math.isfinite(r["ratio"]):
            r["z"] = round((r["ratio"] - baseline) / spread, 2)
            r["copy_ratio"] = round(r["ratio"] / baseline, 3)
        else:
            r["z"] = ""
            r["copy_ratio"] = round(r["ratio"] / baseline, 3) if baseline else ""

        z_ok = isinstance(r["z"], float) and r["z"] >= z_call
        per_sample_ok = r["likely_call"] == "likely_dup"
        junc = r["n_junction"] >= min_junction
        if r["likely_call"] == "unusable":
            r["final_call"], r["call_reason"] = "no_call", r["reason"]
        elif source == FALLBACK_MODE:
            # The baseline may itself be a duplicated state, so depth alone cannot settle it and the
            # junction reads become the arbiter.
            if junc and (z_ok or per_sample_ok):
                r["final_call"], r["call_reason"] = "dup", "junction + elevated over lowest mode"
            elif junc:
                r["final_call"], r["call_reason"] = "dup_tentative", "junction only, baseline uncertain"
            elif z_ok:
                r["final_call"], r["call_reason"] = "ambiguous", "elevated but no junction, baseline uncertain"
            else:
                r["final_call"], r["call_reason"] = "no_dup", "no junction, at or below lowest mode"
        elif per_sample_ok and z_ok:
            r["final_call"], r["call_reason"] = "dup", "per-sample signal and cohort z"
        elif per_sample_ok:
            r["final_call"], r["call_reason"] = "dup_tentative", "per-sample only"
        elif z_ok:
            # DEPTH ALONE IS NOT A DUP CALL. This used to read `dup_tentative` ("cohort z only"),
            # and on the global 602 cohort that promoted 10 samples with ZERO junction reads and no
            # depth step at all (median copy_ratio 2.95, z 5.49) -- the route by which a WHOLE-GENE
            # GCH1 amplicon becomes a promoter call. The geometry is unavoidable: amplicons
            # PfGCH1_dup_1/8/9 cover this unit AND both step windows while the flank windows sit
            # OUTSIDE them, so the steps cancel to ~1.0 while the ratio genuinely doubles. Measured
            # consequence: Pf8 gene-dup carriers were promoter-called at 18.6% vs 10.9% of
            # gene-negatives in the tentative tier, while the CONFIDENT tier was already flat
            # (1/43 vs 12/466, OR 0.90). So the leak was entirely here.
            # `ambiguous` is the honest state and it matches what the FALLBACK_MODE branch above
            # already does with the same evidence. The module's contract has always been that a
            # call needs BOTH signals; this makes the neutral path obey it.
            r["final_call"], r["call_reason"] = "ambiguous", (
                "cohort z with a partial per-sample signal, no junction"
                if r["likely_call"] == "ambiguous" else
                "cohort z only, no per-sample signal")
        elif r["likely_call"] == "ambiguous":
            r["final_call"], r["call_reason"] = "ambiguous", r["reason"]
        else:
            r["final_call"], r["call_reason"] = "no_dup", "neither signal"
    return rows


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--per-sample", nargs="+", required=True,
                   help="microdup.py outputs: dir, glob or files")
    p.add_argument("--cohort-manifest",
                   help="cluster assignment. STRONGLY recommended: the null is built per cluster "
                        "because the single-copy level varies between them by more than the effect.")
    p.add_argument("--out", required=True)
    p.add_argument("--min-neutrals", type=int, default=15,
                   help="below this the neutral null is abandoned for the lowest-mode fallback")
    p.add_argument("--high-prevalence", type=float, default=0.90,
                   help="implied carrier fraction above which the neutral set is not trusted")
    p.add_argument("--z-call", type=float, default=4.0)
    p.add_argument("--min-junction", type=int, default=2)
    a = p.parse_args(argv)

    rows = read_sample_tables(a.per_sample)
    if not rows:
        print("microdup_cohort: no per-sample rows found", file=sys.stderr)
        return 1
    manifest = read_manifest(a.cohort_manifest)
    if not manifest:
        print("microdup_cohort: WARNING no --cohort-manifest; scoring every sample as one group. "
              "Coverage bias is a property of library prep and the single-copy level differs "
              "between clusters by more than the event.", file=sys.stderr)

    groups: dict[tuple[str, str], list[dict]] = {}
    for r in rows:
        r["cohort"] = manifest.get(r["sample"], "all")
        groups.setdefault((r["cohort"], r["name"]), []).append(r)

    scored: list[dict] = []
    for (coh, name), grp in sorted(groups.items()):
        scored.extend(score_group(grp, min_neutrals=a.min_neutrals, high_prev=a.high_prevalence,
                                  z_call=a.z_call, min_junction=a.min_junction))
        src = grp[0].get("null_source")
        print(f"microdup_cohort: {name} / {coh}: n={grp[0]['cohort_n']} "
              f"neutrals={grp[0]['n_neutral']} implied_prev={grp[0]['implied_prevalence']} "
              f"null={src} baseline={grp[0]['baseline_ratio']}"
              + ("  [BASELINE COPIES UNCERTAIN]" if src == FALLBACK_MODE else ""))

    cols = list(scored[0])
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in sorted(scored, key=lambda r: (r["name"], r["cohort"], r["sample"])):
            w.writerow(r)
    n_dup = sum(1 for r in scored if r["final_call"] == "dup")
    print(f"microdup_cohort: {len(scored)} rows -> {a.out}  ({n_dup} dup)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
