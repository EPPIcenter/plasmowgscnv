#!/usr/bin/env python
"""Measure how covscan degrades as a CNV's carrier prevalence rises toward the population mode.

THE QUESTION. GATK-gCNV models its baseline from the cohort, so an amplification carried by a large
fraction of that cohort becomes the baseline and is smoothed away; the only fix is to exclude
carriers explicitly, which requires already knowing who they are. covscan is different -- its null is
an explicit, selectable reference set -- so it *should* survive a high-prevalence event. This harness
measures whether it does, and at what prevalence it stops.

WHAT THE PIPELINE ALREADY TELLS US, and why this is a measurement rather than a fishing trip. On the
2204-sample run two clusters carried the chr11 13-11++ duplication at nearly the same rate and got
opposite answers:

    cluster    n    carriers   neutrals   n_reference   carrier z median
    cohort4    94   73 (78%)   17         89            0.21
    cohort19   21   16 (76%)   5          5             6.53

Same carrier fraction, opposite outcome. So the failure is NOT driven by prevalence directly -- it is
driven by how much of the REFERENCE SET ends up being carriers. cohort4 took 89 of its 94 samples
into the reference because selection is on dispersion and carriers are not noisy; the carriers' own
duplication became the baseline. A SMALL CLEAN NULL BEATS A LARGE CONTAMINATED ONE. Therefore the
primary readout here is `ref_carrier_frac`, not prevalence, and the primary lever under test is
`--ref-neutral-floor` (see reference_samples() in covscan.py), which post-dates that run.

DESIGN, and the two confounds it exists to avoid.

  1. COHORT SIZE. Shrinking a cohort to raise its carrier fraction shrinks the reference set at the
     same time, and the table above says reference size is the thing that matters. So size is held
     FIXED within an arm and only the fraction varies. Run more than one `--sizes` value to separate
     the two effects; do not read a single arm as if it isolated prevalence.

  2. DRAW VARIANCE. A parameter sweep run on freshly drawn samples confounds the parameter with the
     draw. So the draw is made ONCE per (size, fraction, replicate) and every parameter combination
     is scored on that identical sample set. Draws are seeded from the cell, so a rerun reproduces
     them exactly.

Clustering is DELIBERATELY OFF by default: without `--cohort-manifest` each synthetic cohort is one
group, which isolates the null-construction question from cluster-assignment variance. Pass a
manifest for a second pass that puts clustering back in.

INPUT YOU MUST SUPPLY. covscan consumes mosdepth `*.regions.bed.gz`, and the pipeline does NOT
publish those by default (`publish_covscan_mosdepth = false` in conf/params/pf_cnv.config). Either
re-run with that flag on, or point `--regions` at the Nextflow work directory that still holds them.
A published results directory alone is NOT enough -- covscan_track.tsv.gz is post-normalisation and
cannot be fed back in.

    bin/prevalence_subsample.py \\
        --regions /path/to/mosdepth \\
        --truth crt_truth.tsv --gene CRT \\
        --footprints assets/breakpoints_tandem.onebased.tsv \\
        --control-bed assets/covscan_control_regions.bed \\
        --call-regions assets/call_regions.onebased.tsv \\
        --outdir prevalence_sweep --jobs 8

Writes `<outdir>/results.tsv` (one row per cell) and keeps each covscan run under
`<outdir>/runs/<cell>/` so a surprising cell can be opened directly.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


# ---------------------------------------------------------------- inputs


def _open(fn):
    fn = str(fn)
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn, newline="")


def read_truth(fn: str | Path, sample_col: str | None, carrier_col: str | None,
               positive: list[str] | None = None):
    """truth table -> {sample: bool}. Accepts TRUE/FALSE, 1/0, yes/no, or --truth-positive labels.

    The encoding is NOT consistent across this project's truth files -- mdr1_truth.tsv and
    pm_truth.tsv use 1/0, most others use TRUE/FALSE, and samples_for_crt_analysis.tsv uses the
    LABELS `sus_crt_dup` / `neutral` in its `crt_case` column. Parsing only "TRUE" silently yields
    ZERO positives on two of those three. So accept all of them, let `positive` name arbitrary
    labels, and FAIL LOUDLY on an unrecognised token rather than treating it as negative.
    """
    if positive:
        pos = {v.strip().lower() for v in positive}
        truthy, falsy = pos, None          # falsy=None -> "anything not positive is negative"
    else:
        truthy = {"true", "1", "yes", "y", "t"}
        falsy = {"false", "0", "no", "n", "f", "", "na", "nan"}
    out: dict[str, bool] = {}
    with _open(fn) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        cols = rdr.fieldnames or []
        scol = sample_col or next((c for c in ("sample", "Sample", "wgs_micronix") if c in cols), cols[0])
        if carrier_col:
            ccol = carrier_col
        else:
            cand = [c for c in cols if c != scol]
            ccol = next((c for c in cand if "truth" in c.lower() or "case" in c.lower()
                         or "dup" in c.lower() or "carrier" in c.lower()), cand[0] if cand else None)
        if ccol is None:
            raise SystemExit(f"{fn}: cannot find a carrier column; pass --truth-carrier-col")
        for r in rdr:
            v = str(r.get(ccol, "")).strip().lower()
            if v in truthy:
                out[str(r[scol]).strip()] = True
            elif falsy is None or v in falsy:
                out[str(r[scol]).strip()] = False
            else:
                raise SystemExit(
                    f"{fn}: unrecognised carrier value {v!r} in column {ccol!r}. Pass "
                    "--truth-positive to name the label(s) that mean carrier, rather than letting "
                    "an unknown token read as negative.")
    return out, scol, ccol


def find_regions(spec: list[str]) -> dict[str, Path]:
    """dirs / globs / files -> {sample: path}. Sample id is the basename up to the first dot.

    Searches recursively so a Nextflow work directory can be passed straight in. A sample seen more
    than once (the same file staged into several task dirs) keeps the first hit and is counted, so
    the caller is told rather than silently getting an arbitrary one.
    """
    found: dict[str, Path] = {}
    dupes = 0
    for s in spec:
        p = Path(s)
        paths = (sorted(p.rglob("*.regions.bed.gz")) if p.is_dir()
                 else sorted(Path().glob(s)) if any(ch in s for ch in "*?[") else [p])
        for f in paths:
            if not f.name.endswith(".regions.bed.gz"):
                continue
            sample = f.name.split(".")[0]
            if sample in found:
                dupes += 1
                continue
            found[sample] = f.resolve()
    if dupes:
        print(f"[regions] {dupes} duplicate staged copies ignored (kept first hit per sample)",
              file=sys.stderr)
    return found


# ---------------------------------------------------------------- drawing


def draw_cell(carriers: list[str], negatives: list[str], size: int, frac: float, rep: int,
              seed: int) -> tuple[list[str], list[str]] | None:
    """Sample `size` samples with `frac` carriers. None when the pool cannot supply the cell.

    Seeded from (size, frac, rep, seed) so the same cell reproduces exactly across runs and across
    the parameter sweep -- the sweep MUST see one identical draw or parameter effects and draw
    variance are indistinguishable.
    """
    n_car = int(round(size * frac))
    n_neg = size - n_car
    if n_car > len(carriers) or n_neg > len(negatives):
        return None
    key = f"{size}|{frac}|{rep}|{seed}".encode()
    rng = random.Random(int(hashlib.sha256(key).hexdigest()[:16], 16))
    return rng.sample(carriers, n_car), rng.sample(negatives, n_neg)


# ---------------------------------------------------------------- running


def stage_inputs(samples: list[str], regions: dict[str, Path], dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    for s in samples:
        link = dest / regions[s].name
        if link.exists() or link.is_symlink():
            continue
        try:
            link.symlink_to(regions[s])
        except OSError:
            shutil.copy2(regions[s], link)


def build_cmd(args, indir: Path, outdir: Path, neutral_floor: int, ref_min_n: int,
              neutral_file: Path | None) -> list[str]:
    cmd = [sys.executable, "-m", "pf_cnv.covscan",
           "--regions", str(indir),
           "--control-bed", str(args.control_bed),
           "--footprints", str(args.footprints),
           "--ref-neutral-floor", str(neutral_floor),
           "--ref-min-n", str(ref_min_n),
           "--out-prefix", str(outdir / "covscan")]
    if args.call_regions:
        cmd += ["--call-regions", str(args.call_regions)]
    if args.extra_regions:
        cmd += ["--extra-regions", str(args.extra_regions)]
    if args.cohort_manifest:
        cmd += ["--cohort-manifest", str(args.cohort_manifest)]
    if neutral_file is not None:
        cmd += ["--neutral-samples", str(neutral_file)]
    if args.window_size:
        cmd += ["--window-size", str(args.window_size)]
    if args.window_step:
        cmd += ["--window-step", str(args.window_step)]
    cmd += ["--min-group-n", str(args.min_group_n)]
    cmd += list(args.covscan_arg or [])
    return cmd


def run_cell(payload: dict) -> dict:
    """One covscan run + its score row. Runs in a worker process, so it takes/returns plain dicts."""
    outdir = Path(payload["outdir"])
    outdir.mkdir(parents=True, exist_ok=True)
    done = outdir / "covscan_loci.tsv"
    row = dict(payload["row"])
    if not (payload["resume"] and done.exists()):
        log = outdir / "covscan.log"
        with open(log, "w") as fh:
            r = subprocess.run(payload["cmd"], stdout=fh, stderr=subprocess.STDOUT,
                               cwd=payload["cwd"], env=payload["env"])
        if r.returncode != 0:
            row["status"] = f"covscan_exit_{r.returncode}"
            return row
    try:
        row.update(score_run(outdir, payload["gene"], payload["carriers"], payload["negatives"]))
        row["status"] = "ok"
    except Exception as e:                                   # noqa: BLE001 - reported, not raised
        row["status"] = f"score_error: {type(e).__name__}: {e}"
    return row


# ---------------------------------------------------------------- scoring


def _rows(fn: Path) -> list[dict]:
    if not fn.exists():
        return []
    with _open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _med(xs: list[float]) -> float | str:
    if not xs:
        return ""
    xs = sorted(xs)
    n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2


def _f(v) -> float | None:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if x != x else x


def score_run(outdir: Path, gene: str, carriers: list[str], negatives: list[str]) -> dict:
    """Readouts for one covscan run. `ref_carrier_frac` is the point of the whole exercise."""
    car, neg = set(carriers), set(negatives)
    loci = [r for r in _rows(outdir / "covscan_loci.tsv") if r.get("gene") == gene]
    samples = _rows(outdir / "covscan_samples.tsv")

    # --- the diagnostic: how contaminated is the null?
    ref = [r for r in samples if str(r.get("is_reference", "")).strip().lower() in ("true", "1")]
    n_ref = len(ref)
    ref_car = sum(1 for r in ref if r["sample"] in car)
    qc_pass = sum(1 for r in samples if r.get("covscan_qc") == "pass")

    # --- separation. z_own is the sample's own-group z; z is what the call used (may be rescued).
    zc = [z for r in loci if r["sample"] in car and (z := _f(r.get("z"))) is not None]
    zn = [z for r in loci if r["sample"] in neg and (z := _f(r.get("z"))) is not None]
    cn_c = [v for r in loci if r["sample"] in car and (v := _f(r.get("cn_est"))) is not None]

    # --- calling. covscan's per-locus vocabulary is dup / del / ambiguous / no_call / no_footprint.
    #     `ambiguous` is the tentative tier, so score BOTH tiers the way this project always reports
    #     them -- a prevalence effect that only moves calls from `dup` to `ambiguous` is a different
    #     (and milder) failure than one that moves them to `no_call`, and collapsing the two hides it.
    #     `no_footprint` is the line ABSTAINING, not a negative call, so it is counted separately and
    #     never scored as a miss. A sample can carry several footprint rows, so collapse to sample.
    def _samples_with(pred):
        return {r["sample"] for r in loci if pred(str(r.get("call", "")).strip().lower())}

    conf = _samples_with(lambda c: c == "dup")
    tent = conf | _samples_with(lambda c: c == "ambiguous")
    absten = _samples_with(lambda c: c == "no_footprint") - tent
    seen = {r["sample"] for r in loci}
    scored_c, scored_n = len(seen & car), len(seen & neg)

    def _tier(called: set, prefix: str) -> dict:
        tp, fp = len(called & car), len(called & neg)
        return {f"{prefix}_called": len(called), f"{prefix}_tp": tp, f"{prefix}_fp": fp,
                f"{prefix}_recall": round(tp / len(car), 4) if car else "",
                f"{prefix}_precision": round(tp / (tp + fp), 4) if (tp + fp) else ""}

    calls = {**_tier(conf, "conf"), **_tier(tent, "tent"),
             "n_abstain": len(absten), "abstain_carriers": len(absten & car)}

    nq = {}
    for r in samples:
        nq[r.get("null_quality", "?")] = nq.get(r.get("null_quality", "?"), 0) + 1
    ns = {}
    for r in samples:
        src = (r.get("null_source", "") or "").split(":")[0]
        ns[src] = ns.get(src, 0) + 1

    return {
        "n_scored": len(samples), "qc_pass": qc_pass,
        "n_reference": n_ref, "ref_carriers": ref_car,
        "ref_carrier_frac": round(ref_car / n_ref, 4) if n_ref else "",
        "carrier_z_median": _med(zc), "noncarrier_z_median": _med(zn),
        "carrier_cn_median": _med(cn_c),
        **calls,
        "carriers_with_locus_row": scored_c, "negatives_with_locus_row": scored_n,
        "null_quality": json.dumps(nq, sort_keys=True),
        "null_source": json.dumps(ns, sort_keys=True),
    }


# ---------------------------------------------------------------- main

FIELDS = ["cell", "arm", "size", "target_frac", "replicate", "neutral_floor", "ref_min_n",
          "neutrals_given", "neutral_contamination", "n_carriers_drawn", "n_negatives_drawn", "actual_frac",
          "n_scored", "qc_pass", "n_reference", "ref_carriers", "ref_carrier_frac",
          "carrier_z_median", "noncarrier_z_median", "carrier_cn_median",
          # confident tier = call "dup"; tentative also counts "ambiguous". Reported separately
          # because a prevalence effect that only demotes dup -> ambiguous is a milder failure
          # than one that pushes calls to no_call, and one combined number hides which happened.
          "conf_called", "conf_tp", "conf_fp", "conf_recall", "conf_precision",
          "tent_called", "tent_tp", "tent_fp", "tent_recall", "tent_precision",
          "n_abstain", "abstain_carriers",
          "carriers_with_locus_row", "negatives_with_locus_row",
          "null_quality", "null_source", "status"]


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--regions", nargs="+", required=True,
                   help="mosdepth *.regions.bed.gz -- dir (searched recursively, so a Nextflow "
                        "work dir works), glob, or files. NOT published by default: set "
                        "publish_covscan_mosdepth = true, or point at the work dir.")
    p.add_argument("--truth", required=True, help="TSV of sample -> carrier status")
    p.add_argument("--truth-sample-col")
    p.add_argument("--truth-carrier-col")
    p.add_argument("--truth-positive", nargs="+",
                   help="label(s) in the carrier column that mean CARRIER, for truth files that "
                        "use words rather than booleans (samples_for_crt_analysis.tsv: "
                        "--truth-carrier-col crt_case --truth-positive sus_crt_dup). Everything "
                        "else is then negative.")
    p.add_argument("--gene", required=True, help="target gene in covscan_loci.tsv, e.g. CRT")
    p.add_argument("--footprints", required=True, help="assets/breakpoints_tandem.onebased.tsv")
    p.add_argument("--control-bed", required=True, help="assets/covscan_control_regions.bed")
    p.add_argument("--call-regions", help="assets/call_regions.onebased.tsv")
    p.add_argument("--extra-regions")
    p.add_argument("--cohort-manifest",
                   help="OFF by default on purpose: without it each synthetic cohort is ONE group, "
                        "which isolates null construction from cluster-assignment variance. Pass a "
                        "manifest only for a second pass that puts clustering back in.")
    p.add_argument("--outdir", required=True)

    p.add_argument("--sizes", type=int, nargs="+", default=[60, 200],
                   help="cohort sizes. Use >1 to separate cohort size from prevalence -- a single "
                        "arm cannot, because shrinking a cohort also shrinks its reference set.")
    p.add_argument("--fractions", type=float, nargs="+", default=[0.10, 0.25, 0.50, 0.75],
                   help="carrier fractions. Cells the truth pool cannot supply are SKIPPED and "
                        "listed, not silently shrunk.")
    p.add_argument("--replicates", type=int, default=3)
    p.add_argument("--seed", type=int, default=20260907)

    p.add_argument("--sweep-neutral-floor", type=int, nargs="+", default=[10],
                   help="--ref-neutral-floor values. This is the lever under test: it post-dates "
                        "the 2204-sample run whose chr11 signal a contaminated null destroyed.")
    p.add_argument("--sweep-ref-min-n", type=int, nargs="+", default=[50],
                   help="--ref-min-n values. Interacts with --null-full-n (100): at the default 50 "
                        "a group can never reach 'full' null quality.")
    p.add_argument("--neutrals", choices=("none", "truth"), nargs="+", default=["none"],
                   help="'truth' writes the drawn NEGATIVES as --neutral-samples, i.e. an oracle "
                        "upper bound on what the neutral preference can buy. 'none' is the "
                        "realistic case. Give both to bracket it.")
    p.add_argument("--neutral-contamination", type=float, nargs="+", default=[0.0],
                   help="Only meaningful with --neutrals truth, which is an ORACLE: in practice a "
                        "curated neutral list is never perfectly clean. Each value swaps that "
                        "fraction of the neutral list for carriers, so 0.25 means a quarter of the "
                        "samples we CLAIM are CNV-negative actually carry the event. This measures "
                        "how good the list has to be before the rescue stops working -- the whole "
                        "practical question, since a perfect list means you already knew the answer.")

    p.add_argument("--window-size", type=int)
    p.add_argument("--window-step", type=int)
    p.add_argument("--min-group-n", type=int, default=1,
                   help="default 1, not covscan's 20: a synthetic cohort is one group and must not "
                        "be dropped for being small.")
    p.add_argument("--covscan-arg", nargs=argparse.REMAINDER,
                   help="everything after this is passed to covscan verbatim. Must come last.")

    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--resume", action="store_true", help="skip cells that already have output")
    p.add_argument("--dry-run", action="store_true")
    args = p.parse_args(argv)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    truth, scol, ccol = read_truth(args.truth, args.truth_sample_col, args.truth_carrier_col,
                                   args.truth_positive)
    regions = find_regions(args.regions)
    usable = {s: v for s, v in truth.items() if s in regions}
    carriers = sorted(s for s, v in usable.items() if v)
    negatives = sorted(s for s, v in usable.items() if not v)
    print(f"[truth] {args.truth}: sample col {scol!r}, carrier col {ccol!r}")
    print(f"[pool ] {len(truth)} in truth, {len(regions)} with regions, {len(usable)} usable "
          f"-> {len(carriers)} carriers / {len(negatives)} negatives")
    if not carriers or not negatives:
        raise SystemExit("pool has no carriers or no negatives -- check the truth encoding "
                         "(mdr1/pm truth files use 1/0, the rest TRUE/FALSE)")

    env = dict(os.environ)
    src = Path(__file__).resolve().parent.parent / "src"
    if src.is_dir():
        env["PYTHONPATH"] = f"{src}{os.pathsep}{env.get('PYTHONPATH', '')}".rstrip(os.pathsep)
    # covscan pins nothing itself; keep BLAS single-threaded so --jobs means what it says.
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        env.setdefault(k, "1")

    jobs, skipped = [], []
    for size in args.sizes:
        for frac in args.fractions:
            for rep in range(args.replicates):
                drawn = draw_cell(carriers, negatives, size, frac, rep, args.seed)
                if drawn is None:
                    skipped.append((size, frac, rep))
                    continue
                car, neg = drawn
                draw_id = f"n{size}_f{int(round(frac * 100)):02d}_r{rep}"
                indir = outdir / "inputs" / draw_id
                if not args.dry_run:
                    stage_inputs(car + neg, regions, indir)
                    (outdir / "inputs" / f"{draw_id}.samples.tsv").write_text(
                        "sample\tcarrier\n"
                        + "".join(f"{s}\tTRUE\n" for s in car)
                        + "".join(f"{s}\tFALSE\n" for s in neg))
                for nf in args.sweep_neutral_floor:
                    for rmn in args.sweep_ref_min_n:
                        for neu in args.neutrals:
                          for cont in (args.neutral_contamination if neu == "truth" else [0.0]):
                            cell = (f"{draw_id}_nf{nf}_rmn{rmn}_neu-{neu}"
                                    + (f"_c{int(round(cont * 100)):02d}" if neu == "truth" else ""))
                            cdir = outdir / "runs" / cell
                            nfile = None
                            if neu == "truth":
                                # Contaminate deterministically from the cell key so the same list
                                # is reproduced on a rerun, and so contamination levels are NESTED
                                # (the 0.50 list is the 0.25 list plus more) rather than independent
                                # draws -- otherwise the trend across levels is mostly draw noise.
                                k = int(round(len(neg) * cont))
                                k = min(k, len(car))
                                crng = random.Random(int(hashlib.sha256(
                                    f"contam|{draw_id}".encode()).hexdigest()[:16], 16))
                                swap_in = crng.sample(car, len(car))[:k]
                                claimed = list(neg[:len(neg) - k]) + swap_in
                                nfile = (outdir / "inputs"
                                         / f"{draw_id}.neutrals.c{int(round(cont * 100)):02d}.txt")
                                if not args.dry_run:
                                    nfile.write_text("".join(f"{s}\n" for s in claimed))
                            jobs.append({
                                "outdir": str(cdir), "cwd": str(Path.cwd()), "env": env,
                                "gene": args.gene, "carriers": car, "negatives": neg,
                                "resume": args.resume,
                                "cmd": build_cmd(args, indir, cdir, nf, rmn, nfile),
                                "row": {"cell": cell, "arm": f"n{size}", "size": size,
                                        "target_frac": frac, "replicate": rep,
                                        "neutral_floor": nf, "ref_min_n": rmn,
                                        "neutrals_given": neu,
                                        "neutral_contamination": cont,
                                        "n_carriers_drawn": len(car), "n_negatives_drawn": len(neg),
                                        "actual_frac": round(len(car) / (len(car) + len(neg)), 4)},
                            })

    for size, frac, rep in skipped:
        print(f"[skip ] n={size} frac={frac} rep={rep}: pool cannot supply "
              f"{int(round(size * frac))} carriers / {size - int(round(size * frac))} negatives")
    print(f"[plan ] {len(jobs)} cells, {len(skipped)} skipped, jobs={args.jobs}")
    if args.dry_run:
        for j in jobs[:5]:
            print("  " + " ".join(j["cmd"]))
        if len(jobs) > 5:
            print(f"  ... and {len(jobs) - 5} more")
        return 0
    if not jobs:
        raise SystemExit("nothing to run -- every cell was skipped; lower --sizes or --fractions")

    res_fn = outdir / "results.tsv"
    rows: list[dict] = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(run_cell, j): j for j in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            row = fut.result()
            rows.append(row)
            print(f"[{i}/{len(jobs)}] {row['cell']}: {row.get('status')} "
                  f"conf_recall={row.get('conf_recall', '')} "
                  f"tent_recall={row.get('tent_recall', '')} "
                  f"ref_carrier_frac={row.get('ref_carrier_frac', '')} "
                  f"carrier_z={row.get('carrier_z_median', '')}")
            with open(res_fn, "w", newline="") as fh:      # rewritten each time: crash-safe
                w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
                w.writeheader()
                for r in sorted(rows, key=lambda r: r["cell"]):
                    w.writerow(r)

    bad = [r for r in rows if r.get("status") != "ok"]
    print(f"\n[done ] {len(rows)} cells -> {res_fn}" + (f"  ({len(bad)} FAILED)" if bad else ""))
    for r in bad[:10]:
        print(f"  FAIL {r['cell']}: {r['status']}  (see runs/{r['cell']}/covscan.log)")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
