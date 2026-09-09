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
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

from plasgenomicsutils.lib.fws import compute_fws as _compute_fws
from plasgenomicsutils.lib.fws import load_exclude_regions, read_ad_table

__all__ = ["load_exclude_regions", "parse_ad_table", "compute_fws", "main"]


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
    p.add_argument("--out", required=True, help="output TSV: sample, fws, n_sites, monoclonal")
    args = p.parse_args(argv)

    sp = Path(args.samples)
    samples = (
        [x.strip() for x in sp.read_text().splitlines() if x.strip()]
        if sp.exists() else [x for x in args.samples.split(",") if x]
    )

    exclude = load_exclude_regions(args.exclude_call_regions)
    depths = parse_ad_table(args.ad_table, samples, exclude)
    ref, _alt = ref_alt(depths)
    n_sites = int(ref.shape[0])
    if n_sites == 0:
        raise SystemExit("no usable biallelic SNP sites parsed from the AD table")
    fws, n_info = compute_fws(depths, min_depth=args.min_depth, n_bins=args.n_bins,
                              min_pop_alt_samples=args.min_pop_alt_samples)

    with open(args.out, "w") as fo:
        fo.write("sample\tfws\tn_sites\tmonoclonal\n")
        for s, f, n in zip(samples, fws, n_info):
            mono = "" if not np.isfinite(f) else ("True" if f >= args.monoclonal_threshold else "False")
            fval = "" if not np.isfinite(f) else f"{f:.4f}"
            fo.write(f"{s}\t{fval}\t{n}\t{mono}\n")

    n_mono = int(np.sum(fws >= args.monoclonal_threshold))
    n_ok = int(np.sum(np.isfinite(fws)))
    # AlleleDepths.multiallelic_note() reports what the parser had to collapse or trim -- its own
    # view of what it discarded, which used to be invisible. It is '' when nothing happened.
    # Only >=0.3.0 reports what it collapsed or trimmed; older versions simply have nothing to say.
    note = depths.multiallelic_note() if hasattr(depths, "multiallelic_note") else ""
    print(f"fws: {n_ok} samples scored over {n_sites} sites; "
          f"{n_mono} monoclonal (Fws>={args.monoclonal_threshold})"
          + (f"; {note}" if note else ""), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
