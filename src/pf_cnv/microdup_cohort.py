#!/usr/bin/env python
"""Cohort stage for sub-kilobase duplications: score each sample against likely-neutral samples.

Where carriers are the majority, a cohort-median null is itself the duplicated state and nothing
stands out against it. The null is therefore built as follows:

  1. Seed. `microdup.py` gives every sample a verdict from its own reads. The samples it calls
     `likely_neutral` form the null, so prevalence does not bias which samples are used.
  2. Per cluster. Coverage bias comes from library prep, and the single-copy level can differ between
     coverage clusters by more than the event, so each cluster has its own null.
  3. Fallback. When there are too few neutrals, or so few relative to the group that they are likely
     to be mislabelled carriers, the baseline is the lowest mode of the group's ratio distribution
     (see `lowest_mode`). At very high prevalence that mode can itself be the duplicated state, so
     these rows carry `baseline_copies_uncertain` and junction reads decide the call. A group too
     small for a mode estimate uses whatever neutrals it has.

With a neutral null, `dup` needs both the per-sample signal and the cohort z. The per-sample signal
alone gives `dup_tentative`. Depth alone gives `ambiguous`: a whole-gene amplification also raises
the ratio, so depth does not show that this unit is duplicated.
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
    """Lowest local maximum of a KDE on the log ratio: the single-copy level when carriers are the
    majority. None when there are fewer than 20 usable values or scipy is missing.

    Copy states are multiplicative in this statistic, so the baseline is the lowest mode.

      * `bw` is the KDE bandwidth. Narrower values split noisy distributions into spurious modes.
      * `min_frac` is the height a peak needs relative to the tallest one. Lower values accept a
        low-side noise shoulder; higher values discard the single-copy mode when it is a minority,
        which is the case this fallback exists for.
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
    """Robust spread, floored at `floor_frac` of the median.

    If the reference samples agree exactly, a zero MAD would make z undefined and disable calling.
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
            # The group is too small for the mode estimator (which needs 20 samples) but has some
            # neutrals. These are verified per sample, unlike a lowest-mode guess, so
            # `baseline_copies_uncertain` stays False.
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
            # The baseline may itself be a duplicated state, so the junction reads decide.
            # Junction reads too few for the clipped reads at the edges are not evidence, so those
            # samples stay ambiguous here as they do against a neutral baseline.
            if r["likely_call"] == "ambiguous" and junc:
                r["final_call"], r["call_reason"] = "ambiguous", r["reason"]
            elif junc and (z_ok or per_sample_ok):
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
            # Depth alone is not a dup call. A whole-gene amplicon that covers this unit and both
            # step windows, but not the flank windows, cancels the steps while doubling the ratio.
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
                   help="TSV with sample and cohort columns giving the cluster assignment. "
                        "Recommended: the single-copy level can differ between clusters by more "
                        "than the event")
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
