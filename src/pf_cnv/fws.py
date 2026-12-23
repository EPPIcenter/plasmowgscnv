"""Fws within-host diversity -> monoclonality gate for hetblock.

gCNV works on samples of any complexity of infection (COI), but the heterozygosity-block
caller is only valid on **monoclonal** samples (in a polyclonal infection, ~0.5-VAF sites come
from mixed strains, not duplicated divergent copies). So we compute Fws per sample and gate
hetblock on it: Fws >= threshold (default 0.95) == monoclonal.

The Fws math now lives once in ``plasgenomicsutils`` (``plasgenomicsutils.lib.fws``); this
module is a thin adapter that keeps the workflow's CLI, output, and the wgs_cnv_workflow
estimator. It uses ``estimator="ratio"`` (the binned ratio-of-sums the monoclonality
threshold was tuned against — NOT the moimix regression estimator, which differs) over
biallelic SNP sites, matching the historical behaviour exactly.

**Population groups (optional, ``--meta``).** Fws = 1 - Hw/Hs, and Hs is the heterozygosity of the
population. Pooling distinct populations inflates Hs (Wahlund), so a pooled Fws reads too HIGH and
lets mixed samples through the gate. With ``--meta`` each sample is scored against its own group's
allele frequencies. The grouping is the user's: folding a small population into its neighbours is a
judgement about the cohort, so nothing here merges groups. A sample that cannot be scored within a
group falls back to the pooled value, and ``fws_basis`` says so. Without ``--meta`` the output is
the plain pooled table, unchanged.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np

from plasgenomicsutils.lib.fws import compute_fws as _compute_fws
from plasgenomicsutils.lib.fws import load_exclude_regions, read_ad_table

__all__ = ["load_exclude_regions", "parse_ad_table", "compute_fws", "read_groups", "grouped_fws",
           "main"]

UNASSIGNED = "unassigned"
MISSING = {"", "na", "nan", "none", "null"}


def parse_ad_table(fn, samples, exclude=None):
    """Read a bcftools query AD table over biallelic **SNP** sites.

    Returns whatever the installed plasgenomicsutils returns: an :class:`AlleleDepths` (>=0.3.0,
    exposing ``.ref`` / ``.nonref``) or a plain ``(ref, alt)`` tuple (<=0.2.x). Use `ref_alt` to get
    the pair from either -- do NOT unpack or attribute-access this directly.
    """
    return read_ad_table(fn, samples, exclude, snps_only=True)


def ref_alt(depths, alt=None):
    """(ref, alt) matrices from EITHER plasgenomicsutils return shape.

    `src/` is BIND-MOUNTED into the container while plasgenomicsutils is baked into the image, so
    this module routinely runs against a library version it was not developed on -- which is exactly
    how a live run died with `AttributeError: 'tuple' object has no attribute 'n_sites'`. Insulating
    here is the adapter's job; the two-matrix form is the common denominator both versions accept.
    """
    if alt is not None:                       # already the two-matrix form
        return depths, alt
    if hasattr(depths, "ref"):                # >=0.3.0 AlleleDepths
        return depths.ref, depths.nonref
    return depths[0], depths[1]               # <=0.2.x (ref, alt) tuple


def compute_fws(depths, alt=None, min_depth: int = 10, n_bins: int = 10,
                min_pop_alt_samples: int = 2):
    """Per-sample Fws via the wgs_cnv_workflow (ratio-of-sums) estimator.

    Thin wrapper over :func:`plasgenomicsutils.lib.fws.compute_fws` pinned to
    ``estimator="ratio"`` so the tuned monoclonality threshold stays valid.

    Takes whatever ``parse_ad_table`` returned, or the two ``[n_sites, n_samples]`` biallelic
    matrices as ``(ref, alt)``. Normalised to the TWO-MATRIX form before being handed upstream: both
    the 0.2.x and 0.3.x signatures accept that, so this one call works against either installed
    version.
    """
    r, a = ref_alt(depths, alt)
    return _compute_fws(r, a, estimator="ratio", min_depth=min_depth, n_bins=n_bins,
                        min_alt_samples=min_pop_alt_samples)


def read_groups(path, samples, group_col, sample_col="sample"):
    """Metadata TSV -> one group per entry of ``samples`` (`UNASSIGNED` when absent or blank).

    Raises on what can only be a mistake: a missing column, one sample in two groups, or a table
    that matches no sample in the run (usually the wrong id column).
    """
    with open(path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        cols = reader.fieldnames or []
        for c in (sample_col, group_col):
            if c not in cols:
                raise SystemExit(f"--meta {path}: no column '{c}' (found: {', '.join(cols)})")
        groups: dict[str, str] = {}
        for row in reader:
            sid = (row[sample_col] or "").strip()
            grp = (row[group_col] or "").strip()
            if not sid:
                continue
            if grp.lower() in MISSING:
                grp = UNASSIGNED
            if groups.setdefault(sid, grp) != grp:
                raise SystemExit(f"--meta {path}: sample '{sid}' is in two groups "
                                 f"('{groups[sid]}' and '{grp}')")
    if not any(s in groups for s in samples):
        raise SystemExit(f"--meta {path}: column '{sample_col}' matches none of the "
                         f"{len(samples)} samples in this run (e.g. '{samples[0]}')")
    return [groups.get(s, UNASSIGNED) for s in samples]


def grouped_fws(depths, groups, **kw):
    """Fws within each group -> ``(fws, n_sites, basis, pooled_fws)``.

    ``basis`` is ``group``, or ``pooled`` where the sample has no group or its group yields no
    score (a group of one has no population to compare with).
    """
    ref, alt = ref_alt(depths)
    pooled, pooled_n = compute_fws(ref, alt, **kw)
    fws, n_info = pooled.copy(), pooled_n.copy()
    basis = np.full(len(groups), "pooled", dtype=object)
    garr = np.asarray(groups, dtype=object)
    for g in sorted(set(groups) - {UNASSIGNED}):
        idx = np.flatnonzero(garr == g)
        f, n = compute_fws(ref[:, idx], alt[:, idx], **kw)
        ok = np.isfinite(f)
        fws[idx[ok]], n_info[idx[ok]], basis[idx[ok]] = f[ok], n[ok], "group"
    return fws, n_info, basis, pooled


def group_status(groups, basis, min_group_size):
    """Per-sample ``(code, note)`` for the WARNINGS report; `pf_cnv.warn` shows one note per code."""
    sizes = {g: groups.count(g) for g in sorted(set(groups) - {UNASSIGNED})}
    small = ", ".join(f"{g} n={n}" for g, n in sizes.items() if n < min_group_size)
    out = []
    for g, b in zip(groups, basis):
        if g == UNASSIGNED:
            out.append(("no_group", "no group in --fws_meta_fnp; Fws scored against the whole cohort"))
        elif b != "group":
            out.append(("group_unscorable", "no usable sites within the sample's own group; "
                                            "Fws scored against the whole cohort"))
        elif sizes[g] < min_group_size:
            out.append(("small_group", f"group has fewer than {min_group_size} samples, so its allele "
                                       f"frequencies are unreliable; consider merging it ({small})"))
        else:
            out.append(("ok", ""))
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--ad-table", required=True,
                   help="bcftools query TSV: CHROM POS REF ALT then one AD per sample")
    p.add_argument("--samples", required=True,
                   help="comma-separated sample ids in the same column order, or a file (one per line)")
    p.add_argument("--min-depth", type=int, default=10)
    p.add_argument("--n-bins", type=int, default=10)
    p.add_argument("--min-pop-alt-samples", type=int, default=2)
    p.add_argument("--monoclonal-threshold", type=float, default=0.95)
    p.add_argument("--exclude-call-regions",
                   help="call_regions.onebased.tsv whose CNV windows are EXCLUDED from Fws (a CNV there "
                        "would artificially depress Fws)")
    p.add_argument("--meta", help="TSV assigning samples to population groups; Fws is then computed "
                                  "WITHIN each group. Omit for one pooled population")
    p.add_argument("--group-col", default="population", help="--meta column holding the group")
    p.add_argument("--sample-col", default="sample", help="--meta column holding the sample id")
    p.add_argument("--min-group-size", type=int, default=20,
                   help="flag (do not drop) samples whose group is smaller than this")
    p.add_argument("--status-out", help="with --meta: per-sample status TSV for the WARNINGS report")
    p.add_argument("--by-group-dir", help="with --meta: also write one table per group here")
    p.add_argument("--out", required=True,
                   help="output TSV: sample, fws, n_sites, monoclonal; --meta appends fws_group, "
                        "fws_basis (group|pooled) and fws_pooled")
    args = p.parse_args(argv)

    sp = Path(args.samples)
    samples = (
        [x.strip() for x in sp.read_text().splitlines() if x.strip()]
        if sp.exists() else [x for x in args.samples.split(",") if x]
    )

    # before the AD table: that parse is the slow, memory-heavy step, so a bad --meta fails first
    groups = (read_groups(args.meta, samples, args.group_col, args.sample_col)
              if args.meta else None)

    exclude = load_exclude_regions(args.exclude_call_regions)
    depths = parse_ad_table(args.ad_table, samples, exclude)
    ref, _alt = ref_alt(depths)
    n_sites = int(ref.shape[0])
    if n_sites == 0:
        raise SystemExit("no usable biallelic SNP sites parsed from the AD table")
    kw = dict(min_depth=args.min_depth, n_bins=args.n_bins,
              min_pop_alt_samples=args.min_pop_alt_samples)
    header = ["sample", "fws", "n_sites", "monoclonal"]
    if groups is None:
        fws, n_info = compute_fws(depths, **kw)
    else:
        fws, n_info, basis, pooled = grouped_fws(depths, groups, **kw)
        header += ["fws_group", "fws_basis", "fws_pooled"]

    def fmt(f):
        return f"{f:.4f}" if np.isfinite(f) else ""

    rows = []
    for i, (s, f, n) in enumerate(zip(samples, fws, n_info)):
        mono = "" if not np.isfinite(f) else ("True" if f >= args.monoclonal_threshold else "False")
        row = [s, fmt(f), str(n), mono]
        if groups is not None:
            row += [groups[i], basis[i], fmt(pooled[i])]
        rows.append(row)

    def write(path, table):
        with open(path, "w") as fo:
            fo.writelines("\t".join(r) + "\n" for r in [header, *table])

    write(args.out, rows)
    if groups is not None:
        if args.by_group_dir:
            d = Path(args.by_group_dir)
            d.mkdir(parents=True, exist_ok=True)
            used: set[str] = set()
            for g in sorted(set(groups)):
                stem = re.sub(r"[^A-Za-z0-9._-]+", "_", g)
                name, k = stem, 2
                while name.lower() in used:      # "A B" / "A_B", or case-only on a macOS disk
                    name, k = f"{stem}_{k}", k + 1
                used.add(name.lower())
                write(d / f"{name}.fws.tsv", [r for r, gg in zip(rows, groups) if gg == g])
        if args.status_out:
            with open(args.status_out, "w") as fo:
                fo.write("sample\tfws_status\tnote\n")
                for s, (code, note) in zip(samples, group_status(groups, basis, args.min_group_size)):
                    fo.write(f"{s}\t{code}\t{note}\n")

    n_mono = int(np.sum(fws >= args.monoclonal_threshold))
    n_ok = int(np.sum(np.isfinite(fws)))
    # AlleleDepths.multiallelic_note() reports what the parser had to collapse or trim -- its own
    # view of what it discarded, which used to be invisible. It is '' when nothing happened.
    # Only >=0.3.0 reports what it collapsed or trimmed; older versions simply have nothing to say.
    note = depths.multiallelic_note() if hasattr(depths, "multiallelic_note") else ""
    print(f"fws: {n_ok} samples scored over {n_sites} sites; "
          f"{n_mono} monoclonal (Fws>={args.monoclonal_threshold})"
          + (f"; {note}" if note else ""), file=sys.stderr)
    if groups is not None:
        for g in sorted(set(groups)):
            m = np.asarray([gg == g for gg in groups])
            print(f"fws: group {g}: {int(m.sum())} samples, "
                  f"{int(np.sum(fws[m] >= args.monoclonal_threshold))} monoclonal "
                  f"({int(np.sum(pooled[m] >= args.monoclonal_threshold))} if pooled)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
