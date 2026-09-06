#!/usr/bin/env python
"""Rebuild the hetblock + genotype + integrate outputs of a PUBLISHED results dir, no BAMs.

Every input those three stages need is already in a results dir, so a change to the block caller,
the coverage genotyper or the truth table can be replayed over an existing cohort instead of
re-running the pipeline (which would re-do gCNV and re-pile every BAM):

  stage      needs                                        published as
  ---------  -------------------------------------------  -------------------------------------
  hetblock   classified per-site pileup + Fws              hetblock/het_sites.tsv.gz, fws/fws.tsv
  genotype   gCNV segments + denoised copy ratios          gcnv/*.segments.vcf.gz,
                                                           gcnv/combined_denoised_copy_ratios.tsv.gz
  integrate  the above + faceaway + naivecov + delbreak    faceaway/faceaway.tsv,
                                                           naivecov/naivecov_summary.tsv.gz,
                                                           delbreak/delbreak.tsv

`hetblock/het_sites.tsv.gz` is the mpileup result already frozen to disk, so replaying the block
caller is exact -- ``pf_cnv.hetblock.summarize`` is called directly, the same function ``analyze``
uses after piling up a BAM. What CANNOT be replayed is anything needing new reads: a different
``het_vaf_low`` / ``--min-depth`` / strand-bias cutoff / blacklist changes which sites exist, and
those are filtered during the pileup. This tool refuses to pretend otherwise -- see --check.

Older results dirs predate delbreak publishing; --delbreak-from-evidence reconstructs it exactly
from the backed-up integrate/evidence.tsv (deletion_present/deletion_type/breakpoint_region are all
carried there by the delbreak_coverage_pattern and delbreak_breakpoint lines).

Usage:
    bin/backfill_from_results.py --results DIR [--assets DIR] [--jobs N]
                                 [--fws-monoclonal-threshold F] [--dry-run] [--check]

Everything it would overwrite is copied to <results>/backfill_backup_<UTC stamp>/ first.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from pf_cnv.hetblock import summarize, write_block_bed, write_summary_tsv  # noqa: E402

# what the tool rewrites -- and therefore what it backs up first
REWRITES = [
    "hetblock/het_summary.tsv",
    "blocks/het/het_blocks.bed",
    "blocks/het_subthreshold/het_blocks.subthreshold.bed",
    "blocks/gcnv/gcnv_blocks.bed",
    "integrate/calls.tsv",
    "integrate/evidence.tsv",
    "integrate/breakpoints.tsv",
    "integrate/amplicon_scores.tsv",
]


def log(msg: str) -> None:
    print(f"[backfill] {msg}", file=sys.stderr, flush=True)


def _open(fn: Path):
    return gzip.open(fn, "rt") if str(fn).endswith(".gz") else open(fn, newline="")


# --------------------------------------------------------------------------- #
# preflight
# --------------------------------------------------------------------------- #
REQUIRED = {
    "hetblock/het_sites.tsv.gz": "hetblock site table (the frozen pileup)",
    "gcnv/combined_denoised_copy_ratios.tsv.gz": "denoised copy ratios",
}
OPTIONAL = {
    "fws/fws.tsv": "Fws (monoclonality gate)",
    "faceaway/faceaway.tsv": "everted-pair evidence",
    "naivecov/naivecov_summary.tsv.gz": "naive coverage blocks",
    "delbreak/delbreak.tsv": "hrp2/hrp3 deletion breakpoints",
    "integrate/evidence.tsv": "previous evidence (delbreak fallback)",
}


def preflight(results: Path) -> dict[str, Path | None]:
    found: dict[str, Path | None] = {}
    missing = []
    for rel, what in REQUIRED.items():
        p = results / rel
        found[rel] = p if p.exists() else None
        if not p.exists():
            missing.append(f"  MISSING  {rel:52s} ({what})")
        else:
            log(f"found    {rel:52s} ({what})")
    for rel, what in OPTIONAL.items():
        p = results / rel
        found[rel] = p if p.exists() else None
        log(f"{'found   ' if p.exists() else 'absent  '} {rel:52s} ({what})")
    n_seg = len(list((results / "gcnv").glob("*.segments.vcf.gz")))
    log(f"found    {n_seg} gcnv/*.segments.vcf.gz")
    if not n_seg:
        missing.append("  MISSING  gcnv/*.segments.vcf.gz (per-sample gCNV segments)")
    if missing:
        raise SystemExit("cannot backfill; the results dir is missing:\n" + "\n".join(missing))
    return found


def backup(results: Path, stamp: str, dry: bool) -> Path:
    dest = results / f"backfill_backup_{stamp}"
    log(f"backup -> {dest}")
    for rel in REWRITES:
        src = results / rel
        if not src.exists():
            continue
        out = dest / rel
        if dry:
            log(f"  (dry-run) would copy {rel}")
            continue
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, out)
        log(f"  copied {rel}")
    return dest


# --------------------------------------------------------------------------- #
# hetblock: replay the block caller over the frozen pileup
# --------------------------------------------------------------------------- #
def load_call_regions(fn: Path) -> dict[str, dict]:
    with open(fn, newline="") as fh:
        return {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}


def load_fws(fn: Path | None) -> dict[str, float]:
    if not fn or not fn.exists():
        return {}
    out = {}
    with _open(fn) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                out[r["sample"]] = float(r["fws"])
            except (KeyError, TypeError, ValueError):
                continue
    return out


def rebuild_hetblock(results: Path, regions: dict[str, dict], fws: dict[str, float],
                     mono_thr: float, present_gene_flank: int, workdir: Path,
                     dry: bool) -> Path | None:
    sites_fn = results / "hetblock/het_sites.tsv.gz"
    prev_fn = results / "hetblock/het_summary.tsv"
    # the site table has no `gene` column: a site belongs to whichever call region contains it
    by_chrom: dict[str, list[tuple[int, int, str]]] = {}
    for g, r in regions.items():
        by_chrom.setdefault(r["chrom"], []).append((int(r["call_start"]), int(r["call_end"]), g))

    # (sample, gene) -> [het records], plus the status tallies summarize() reports
    het: dict[tuple[str, str], list[tuple[int, float, float]]] = {}
    tally: dict[tuple[str, str], list[int]] = {}   # [n_candidate, n_artifact, n_blacklist, n_lowqc]
    log("replaying the block caller over het_sites.tsv.gz ...")
    with _open(sites_fn) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pos = int(row["pos"])
            for cs, ce, g in by_chrom.get(row["chrom"], ()):
                if not (cs <= pos <= ce):
                    continue
                k = (row["sample"], g)
                t = tally.setdefault(k, [0, 0, 0, 0])
                t[0] += 1
                st = row["status"]
                if st == "het":
                    het.setdefault(k, []).append(
                        (pos, float(row["vaf"]), float(row["sb_phred"])))
                elif st == "artifact":
                    t[1] += 1
                elif st == "blacklist":
                    t[2] += 1
                elif st == "lowqc":
                    t[3] += 1

    # every (sample x gene) that the previous summary covered must reappear, even with zero sites
    keys = set(tally)
    if prev_fn.exists():
        with open(prev_fn, newline="") as fh:
            keys |= {(r["sample"], r["gene"]) for r in csv.DictReader(fh, delimiter="\t")}
    samples = sorted({s for s, _ in keys})
    log(f"  {len(samples)} samples x {len(regions)} call regions -> {len(keys)} rows")

    het_dir = workdir / "het"
    het_dir.mkdir(parents=True, exist_ok=True)
    bed_main, bed_sub = [], []
    n_multi = 0
    for s, g in sorted(keys):
        if g not in regions:
            continue
        cr = regions[g]
        res = summarize(
            het.get((s, g), []),
            n_candidate=tally.get((s, g), [0, 0, 0, 0])[0],
            n_artifact=tally.get((s, g), [0, 0, 0, 0])[1],
            n_blacklist=tally.get((s, g), [0, 0, 0, 0])[2],
            n_lowqc=tally.get((s, g), [0, 0, 0, 0])[3],
            sample=s, chrom=cr["chrom"],
            start=int(cr["call_start"]), end=int(cr["call_end"]),
            gene_start=int(cr["gene_start"]), gene_end=int(cr["gene_end"]),
            present_gene_flank=present_gene_flank,
        )
        res.gene = g
        f = fws.get(s)
        res.fws = f
        res.monoclonal = "unknown" if f is None else str(f >= mono_thr)
        if res.monoclonal == "False":
            res.reason = "polyclonal"
            res.present = False          # mirrors --require-monoclonal
        if len(res.blocks) > 1:
            n_multi += 1
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            write_summary_tsv(res, td / "s.tsv")
            write_block_bed(res, td / "m.bed", td / "b.bed",
                            present_gene_flank=present_gene_flank)
            rows = (td / "s.tsv").read_text().split("\n")
            (het_dir / f"{s}.{g}.het_summary.tsv").write_text("\n".join(rows))
            bed_main.append((td / "m.bed").read_text())
            bed_sub.append((td / "b.bed").read_text())
    log(f"  {n_multi} (sample x gene) rows carry more than one qualifying block")

    if dry:
        return het_dir
    # cohort files, exactly as COLLATE_HET_SUMMARY / COLLATE_HET_BLOCK build them
    parts = sorted(het_dir.glob("*.het_summary.tsv"))
    with open(results / "hetblock/het_summary.tsv", "w") as fo:
        for i, fn in enumerate(parts):
            lines = fn.read_text().rstrip("\n").split("\n")
            fo.write(("\n".join(lines) if i == 0 else "\n".join(lines[1:])) + "\n")
    (results / "blocks/het").mkdir(parents=True, exist_ok=True)
    (results / "blocks/het_subthreshold").mkdir(parents=True, exist_ok=True)
    (results / "blocks/het/het_blocks.bed").write_text("".join(bed_main))
    (results / "blocks/het_subthreshold/het_blocks.subthreshold.bed").write_text("".join(bed_sub))
    log(f"  wrote hetblock/het_summary.tsv and the two block BEDs")
    return het_dir


# --------------------------------------------------------------------------- #
# genotype: re-derive *.gt.tsv from the published segments + dCR
# --------------------------------------------------------------------------- #
def split_dcr(combined: Path, out_dir: Path) -> dict[str, Path]:
    """combined_denoised_copy_ratios.tsv.gz -> one CONTIG/START/END/RATIO file per sample."""
    out_dir.mkdir(parents=True, exist_ok=True)
    handles: dict[str, object] = {}
    paths: dict[str, Path] = {}
    with gzip.open(combined, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            si = header.index("sample")
        except ValueError:
            raise SystemExit("combined dCR has no `sample` column")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= si:
                continue
            s = f[si]
            h = handles.get(s)
            if h is None:
                paths[s] = out_dir / f"{s}.dCR.tsv"
                h = handles[s] = open(paths[s], "w")
                h.write("CONTIG\tSTART\tEND\tLINEAR_COPY_RATIO\n")
            # The published combined dCR is 0-based half-open (house rule); a per-sample
            # .dCR.tsv is GATK's OWN format and its consumers read it in GATK space, so put the
            # START back. See modules/local/gcnv/main.nf COMBINE_DCR.
            f[1] = str(int(f[1]) + 1) if f[1].lstrip("-").isdigit() else f[1]
            h.write("\t".join(f[:4]) + "\n")
    for h in handles.values():
        h.close()
    return paths


def run_genotype(results: Path, workdir: Path, assets: Path, call_regions: Path, bcftools: str,
                 jobs: int, dry: bool) -> tuple[Path, Path]:
    dcr_dir, gt_dir = workdir / "dcr", workdir / "gt"
    amp_dir = workdir / "amp"
    for d in (gt_dir, amp_dir):
        d.mkdir(parents=True, exist_ok=True)
    log("splitting the combined dCR table per sample ...")
    dcrs = split_dcr(results / "gcnv/combined_denoised_copy_ratios.tsv.gz", dcr_dir)
    segs = {p.name.replace(".segments.vcf.gz", ""): p
            for p in (results / "gcnv").glob("*.segments.vcf.gz")}
    both = sorted(set(dcrs) & set(segs))
    log(f"  {len(dcrs)} dCR tables, {len(segs)} segment VCFs, {len(both)} samples with both")
    for s in sorted(set(dcrs) ^ set(segs)):
        log(f"  WARNING: {s} has only one of (dCR, segments) -- skipped")
    if dry:
        return gt_dir, amp_dir

    dtd = assets / "breakpoints_dtd.onebased.tsv"

    def one(s: str) -> str | None:
        seg_tsv = workdir / "dcr" / f"{s}.segments.tsv"
        with open(seg_tsv, "w") as fo:
            r = subprocess.run(
                [bcftools, "query", "-f",
                 "%CHROM\t%POS\t%INFO/END\t[%CN\t%QS\t%QA\t%NP]\n", str(segs[s])],
                stdout=fo, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0:
            return f"{s}: bcftools query failed: {r.stderr.strip()[:200]}"
        cmd = [sys.executable, "-m", "pf_cnv.genotype", "--sample", s,
               "--segments", str(seg_tsv), "--dcr", str(dcrs[s]),
               "--call-regions", str(call_regions),
               "--breakpoints-tandem", str(assets / "breakpoints_tandem.onebased.tsv"),
               "--out-amplicon", str(amp_dir / f"{s}.amplicon_scores.tsv"),
               "--out", str(gt_dir / f"{s}.gt.tsv")]
        if dtd.exists():
            cmd += ["--breakpoints-dtd", str(dtd)]
        env = {"PYTHONPATH": str(Path(__file__).resolve().parent.parent / "src")}
        import os
        r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, **env})
        return None if r.returncode == 0 else f"{s}: genotype failed: {r.stderr.strip()[-300:]}"

    log(f"re-deriving *.gt.tsv for {len(both)} samples ({jobs} workers) ...")
    errs = [e for e in ThreadPoolExecutor(jobs).map(one, both) if e]
    for e in errs[:10]:
        log(f"  ERROR {e}")
    if errs:
        raise SystemExit(f"genotype failed for {len(errs)} sample(s); aborting before integrate")
    log(f"  wrote {len(list(gt_dir.glob('*.gt.tsv')))} gt tables")
    return gt_dir, amp_dir


# --------------------------------------------------------------------------- #
# delbreak: published, or reconstructed from a previous evidence.tsv
# --------------------------------------------------------------------------- #
_CONFIRMED = {"Chromosome 11 recombination", "Chromosome 5 recombination", "Telomere healing"}


def delbreak_from_evidence(evidence: Path, out: Path) -> Path:
    """Rebuild delbreak.tsv from integrate/evidence.tsv.

    Exact for the fields integrate reads: deletion_present (delbreak_coverage_pattern.call),
    breakpoint_region (its detail), deletion_type (delbreak_breakpoint.detail), and the
    indeterminate bit of call_status (delbreak_indeterminate.call, where that line exists).
    Prefer the published delbreak/delbreak.tsv whenever the results dir has one -- this path is
    only for dirs written before delbreak was collated."""
    rows: dict[tuple[str, str], dict] = {}
    with _open(evidence) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r["sample"], r["gene"])
            if r["line"] == "delbreak_coverage_pattern":
                rows.setdefault(k, {}).update(
                    deletion_present=str(r["call"] == "1"), breakpoint_region=r["detail"])
            elif r["line"] == "delbreak_breakpoint":
                rows.setdefault(k, {}).update(deletion_type=r["detail"])
            elif r["line"] == "delbreak_indeterminate" and r["call"] == "1":
                # `call_status` itself is not recoverable from evidence.tsv, but integrate only ever
                # tests startswith("indeterminate"), so the behaviour is. Dirs written before this
                # line existed get "" and fall through -- deliberately NOT guessed: a wrong
                # "no_deletion" would report a depleted-but-unmechanised hrp window as a confident
                # negative, which is the bug this line exists to prevent.
                rows.setdefault(k, {}).update(call_status="indeterminate")
    cols = ["sample", "gene", "deletion_present", "deletion_type", "call_status", "breakpoint_region"]
    with open(out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for (s, g), v in sorted(rows.items()):
            fo.write("\t".join([s, g, v.get("deletion_present", "False"),
                                 v.get("deletion_type", ""), v.get("call_status", ""),
                                 v.get("breakpoint_region", "")]) + "\n")
    log(f"  reconstructed {len(rows)} delbreak rows from {evidence.name}")
    return out


# --------------------------------------------------------------------------- #
def pin_call_regions(results: Path, assets: Path, workdir: Path) -> Path:
    """Restrict call_regions.onebased.tsv to the genes this results dir ALREADY has.

    A results dir is a snapshot of the assets as they were when it ran. Rebuilding with today's
    call_regions.onebased.tsv would silently fold in regions added since (K13 was added 2026-08-24, long after
    these cohorts ran), so the diff would no longer be attributable to the code change under test.
    Pinning keeps the rebuild comparable to the file it replaces. Drop --pin-regions to take the
    current asset as-is and genuinely add the new regions."""
    src = assets / "call_regions.onebased.tsv"
    have: set[str] = set()
    for rel, col in (("integrate/calls.tsv", "gene"), ("hetblock/het_summary.tsv", "gene")):
        fn = results / rel
        if fn.exists():
            with open(fn, newline="") as fh:
                have |= {r[col] for r in csv.DictReader(fh, delimiter="\t")}
            break
    if not have:
        log("  --pin-regions: no previous calls/het summary to pin to; using assets as-is")
        return src
    with open(src, newline="") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        rows = [r for r in rdr if r["gene"] in have]
        cols = rdr.fieldnames
    dropped = sorted({r["gene"] for r in csv.DictReader(open(src, newline=""), delimiter="\t")} - have)
    out = workdir / "call_regions.pinned.tsv"
    with open(out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(r[c] for c in cols) + "\n")
    log(f"  --pin-regions: {len(rows)} regions kept ({', '.join(sorted(have))})"
        + (f"; DROPPED {', '.join(dropped)} (added to the asset after this run)" if dropped else ""))
    return out


def main(argv: list[str] | None = None) -> int:
    root = Path(__file__).resolve().parent.parent
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", required=True, help="a published results dir (params.outdir)")
    p.add_argument("--assets", default=str(root / "assets"), help="repo assets/ dir")
    p.add_argument("--bcftools", default="bcftools")
    p.add_argument("--jobs", type=int, default=8)
    p.add_argument("--fws-monoclonal-threshold", type=float, default=0.90,
                   help="Fws >= this => monoclonal (keep in step with params.fws_monoclonal_threshold)")
    p.add_argument("--het-cov-overlap-flank", type=int, default=2000)
    p.add_argument("--present-gene-flank", type=int, default=2000,
                   help="keep in step with params.het_present_gene_flank")
    p.add_argument("--faceaway-proportion-threshold", type=float, default=0.025)
    p.add_argument("--faceaway-min-reads", type=int, default=40)
    p.add_argument("--pin-regions", action="store_true",
                   help="restrict to the call regions this results dir already has, so regions added "
                        "to the asset since the run do not silently appear in the rebuild")
    p.add_argument("--delbreak-from-evidence", action="store_true",
                   help="results dir predates delbreak publishing: rebuild it from the backed-up "
                        "integrate/evidence.tsv (exact)")
    p.add_argument("--workdir", help="scratch dir (default: a temp dir, removed on exit)")
    p.add_argument("--dry-run", action="store_true", help="report the plan; write nothing")
    p.add_argument("--check", action="store_true", help="preflight the inputs only")
    args = p.parse_args(argv)

    results, assets = Path(args.results), Path(args.assets)
    if not results.is_dir():
        raise SystemExit(f"not a directory: {results}")
    log(f"results dir: {results}")
    found = preflight(results)
    if args.check:
        log("preflight OK (--check: stopping here)")
        return 0

    if not shutil.which(args.bcftools):
        raise SystemExit(f"bcftools not found on PATH as {args.bcftools!r} "
                         "(activate the pf_cnv env or pass --bcftools)")

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    backup_dir = backup(results, stamp, args.dry_run)

    tmp = None
    if args.workdir:
        workdir = Path(args.workdir); workdir.mkdir(parents=True, exist_ok=True)
    else:
        tmp = tempfile.TemporaryDirectory(); workdir = Path(tmp.name)
    log(f"workdir: {workdir}")

    try:
        call_regions = (pin_call_regions(results, assets, workdir) if args.pin_regions
                        else assets / "call_regions.onebased.tsv")
        regions = load_call_regions(call_regions)
        fws = load_fws(found.get("fws/fws.tsv"))
        log(f"Fws for {len(fws)} samples; monoclonal threshold {args.fws_monoclonal_threshold}")
        rebuild_hetblock(results, regions, fws, args.fws_monoclonal_threshold,
                         args.present_gene_flank, workdir, args.dry_run)
        gt_dir, amp_dir = run_genotype(results, workdir, assets, call_regions, args.bcftools,
                                       args.jobs, args.dry_run)
        if args.dry_run:
            log("dry-run: stopping before integrate")
            return 0

        # delbreak: prefer the published cohort file; else rebuild from the BACKED-UP evidence
        db = found.get("delbreak/delbreak.tsv")
        if db is None and args.delbreak_from_evidence:
            prev_ev = backup_dir / "integrate/evidence.tsv"
            if not prev_ev.exists():
                raise SystemExit("--delbreak-from-evidence needs a previous integrate/evidence.tsv")
            db = delbreak_from_evidence(prev_ev, workdir / "delbreak.tsv")
        elif db is None:
            log("WARNING: no delbreak input -- hrp2/hrp3 deletion evidence will be ABSENT from the "
                "rebuilt calls. Re-run with --delbreak-from-evidence to keep it.")

        cmd = [sys.executable, "-m", "pf_cnv.integrate",
               "--genotype", str(gt_dir),
               "--hetblock", str(results / "hetblock/het_summary.tsv"),
               "--amplicon", str(amp_dir),
               "--call-regions", str(call_regions),
               "--het-cov-overlap-flank", str(args.het_cov_overlap_flank),
               "--faceaway-proportion-threshold", str(args.faceaway_proportion_threshold),
               "--faceaway-min-reads", str(args.faceaway_min_reads),
               "--outdir", str(results / "integrate")]
        if found.get("faceaway/faceaway.tsv"):
            cmd += ["--faceaway", str(found["faceaway/faceaway.tsv"])]
        if found.get("naivecov/naivecov_summary.tsv.gz"):
            cmd += ["--naivecov", str(found["naivecov/naivecov_summary.tsv.gz"])]
        if db:
            cmd += ["--delbreak", str(db)]
        log("re-integrating ...")
        import os
        env = {**os.environ, "PYTHONPATH": str(root / "src")}
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        sys.stderr.write(r.stdout + r.stderr)
        if r.returncode != 0:
            raise SystemExit("integrate failed; the backup still holds the previous outputs at "
                             f"{backup_dir}")
        log(f"done. previous outputs kept at {backup_dir}")
    finally:
        if tmp:
            tmp.cleanup()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
