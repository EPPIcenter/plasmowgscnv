"""Fws within-host diversity -> monoclonality gate for hetblock.

gCNV works on samples of any complexity of infection (COI), but the heterozygosity-block
caller is only valid on **monoclonal** samples (in a polyclonal infection, ~0.5-VAF sites come
from mixed strains, not duplicated divergent copies). So we compute Fws per sample and gate
hetblock on it: Fws >= threshold (default 0.95) == monoclonal.

Fws is the binned within-host / population heterozygosity statistic (Manske 2012; the estimator
in moimix::getFws). It needs a cohort so population allele frequencies can be estimated, plus
per-sample allele depths (AD) at biallelic SNP sites (the same trusted sites hetblock uses):

  * population allele frequency p_i at site i = Sigma_s alt_si / Sigma_s (ref_si + alt_si)
  * population heterozygosity Hs_i = 2 p_i (1 - p_i)
  * within-sample allele frequency q_si = alt_si / (ref_si + alt_si)
  * within-sample heterozygosity Hw_si = 2 q_si (1 - q_si)
  * bin sites by population MAF; per sample Fws = 1 - Sigma_bins mean(Hw) / Sigma_bins mean(Hs)

Binning by allele frequency (vs a raw ratio of sums) down-weights the many rare sites and is
what moimix does. Excluding SSE artifact sites (a blacklist) matters here too: a strand-biased
fake het inflates Hw and would push a truly monoclonal sample below the threshold.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np


def load_exclude_regions(call_regions_fn: str | Path | None) -> dict[str, list[tuple[int, int]]]:
    """CNV call windows to EXCLUDE from Fws. A CNV inside these inflates within-sample
    heterozygosity and would artificially depress Fws (a monoclonal sample would look
    polyclonal), so Fws is computed over the trusted loci OUTSIDE the CNV-investigation windows.
    Reads call_regions.tsv (chrom, call_start, call_end)."""
    import csv

    excl: dict[str, list[tuple[int, int]]] = {}
    if not call_regions_fn:
        return excl
    with open(call_regions_fn, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            excl.setdefault(row["chrom"], []).append(
                (int(row["call_start"]), int(row["call_end"]))
            )
    return excl


def _in_excluded(chrom: str, pos: int, excl: dict[str, list[tuple[int, int]]]) -> bool:
    for s, e in excl.get(chrom, ()):
        if s <= pos <= e:
            return True
    return False


def parse_ad_table(
    fn: str | Path,
    samples: list[str],
    exclude: dict[str, list[tuple[int, int]]] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Read a bcftools query TSV: CHROM POS REF ALT then one AD ("ref,alt") per sample.

    Returns (ref[n_sites, n_samples], alt[n_sites, n_samples]) for biallelic SNP sites,
    dropping sites inside any excluded CNV window.
    """
    exclude = exclude or {}
    ref_rows, alt_rows = [], []
    n_col_mismatch = 0
    seen_col_counts: set[int] = set()
    with open(fn) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom, pos, r, a = f[0], f[1], f[2], f[3]
            if len(r) != 1 or len(a) != 1 or a in (".", "<*>"):
                continue
            if _in_excluded(chrom, int(pos), exclude):
                continue
            ads = f[4:]
            if len(ads) != len(samples):
                n_col_mismatch += 1
                seen_col_counts.add(len(ads))
                continue
            refs, alts = [], []
            ok = True
            for ad in ads:
                parts = ad.split(",")
                if len(parts) < 2 or parts[0] in (".", ""):
                    refs.append(0); alts.append(0)
                else:
                    try:
                        refs.append(int(parts[0])); alts.append(int(parts[1]))
                    except ValueError:
                        ok = False; break
            if ok:
                ref_rows.append(refs); alt_rows.append(alts)
    # Fail fast with an actionable message: if EVERY site was dropped purely because the AD column
    # count never matched len(samples), the AD table and the sample list are misaligned (classically
    # a multi-@RG-SM BAM inflating bcftools columns -- see FWS_MPILEUP --ignore-RG). Silently
    # returning an empty array would surface only as the opaque "no usable biallelic SNP sites".
    if not ref_rows and n_col_mismatch:
        raise ValueError(
            f"AD table has {sorted(seen_col_counts)} value column(s) per site but {len(samples)} "
            f"samples were given -- all {n_col_mismatch} sites dropped. The AD columns and sample "
            f"list are misaligned (e.g. a multi-@RG-SM BAM adds columns; run mpileup with --ignore-RG)."
        )
    return np.array(ref_rows, dtype=float), np.array(alt_rows, dtype=float)


def compute_fws(
    ref: np.ndarray,
    alt: np.ndarray,
    min_depth: int = 10,
    n_bins: int = 10,
    min_pop_alt_samples: int = 2,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (fws[n_samples], n_informative_sites[n_samples]).

    ref/alt are [n_sites, n_samples] allele depths. NaN Fws for samples with no usable sites.
    """
    depth = ref + alt
    n_sites, n_samples = ref.shape

    # population allele frequency from summed counts across samples (only covered entries)
    tot_alt = alt.sum(axis=1)
    tot_dp = depth.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = np.where(tot_dp > 0, tot_alt / tot_dp, np.nan)
    maf = np.minimum(p, 1 - p)
    Hs = 2 * p * (1 - p)

    # keep polymorphic sites seen as alt in >= min_pop_alt_samples samples
    alt_present = (alt > 0).sum(axis=1)
    site_ok = (Hs > 0) & (alt_present >= min_pop_alt_samples) & np.isfinite(maf)

    # bin sites by population MAF (0..0.5)
    edges = np.linspace(0, 0.5, n_bins + 1)
    bin_idx = np.clip(np.digitize(maf, edges[1:-1]), 0, n_bins - 1)

    fws = np.full(n_samples, np.nan)
    n_info = np.zeros(n_samples, dtype=int)

    with np.errstate(invalid="ignore", divide="ignore"):
        q = np.where(depth > 0, alt / depth, np.nan)
    Hw = 2 * q * (1 - q)

    for s in range(n_samples):
        usable = site_ok & (depth[:, s] >= min_depth)
        if not usable.any():
            continue
        sum_hw = 0.0
        sum_hs = 0.0
        for b in range(n_bins):
            sel = usable & (bin_idx == b)
            if not sel.any():
                continue
            sum_hw += np.nanmean(Hw[sel, s])
            sum_hs += np.nanmean(Hs[sel])
        if sum_hs > 0:
            fws[s] = 1.0 - sum_hw / sum_hs
            n_info[s] = int(usable.sum())
    return fws, n_info


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--ad-table", required=True,
                   help="bcftools query TSV: CHROM POS REF ALT then one AD per sample")
    p.add_argument("--samples", required=True,
                   help="comma-separated sample ids in the same column order, or a file (one per line)")
    p.add_argument("--min-depth", type=int, default=10)
    p.add_argument("--n-bins", type=int, default=10)
    p.add_argument("--monoclonal-threshold", type=float, default=0.95)
    p.add_argument("--exclude-call-regions",
                   help="call_regions.tsv whose CNV windows are EXCLUDED from Fws (a CNV there "
                        "would artificially depress Fws)")
    p.add_argument("--out", required=True, help="output TSV: sample, fws, n_sites, monoclonal")
    args = p.parse_args(argv)

    sp = Path(args.samples)
    samples = (
        [x.strip() for x in sp.read_text().splitlines() if x.strip()]
        if sp.exists() else [x for x in args.samples.split(",") if x]
    )

    exclude = load_exclude_regions(args.exclude_call_regions)
    ref, alt = parse_ad_table(args.ad_table, samples, exclude)
    if ref.size == 0:
        raise SystemExit("no usable biallelic SNP sites parsed from the AD table")
    fws, n_info = compute_fws(ref, alt, args.min_depth, args.n_bins)

    with open(args.out, "w") as fo:
        fo.write("sample\tfws\tn_sites\tmonoclonal\n")
        for s, f, n in zip(samples, fws, n_info):
            mono = "" if not np.isfinite(f) else ("True" if f >= args.monoclonal_threshold else "False")
            fval = "" if not np.isfinite(f) else f"{f:.4f}"
            fo.write(f"{s}\t{fval}\t{n}\t{mono}\n")

    n_mono = int(np.sum(fws >= args.monoclonal_threshold))
    n_ok = int(np.sum(np.isfinite(fws)))
    print(f"fws: {n_ok} samples scored over {ref.shape[0]} sites; "
          f"{n_mono} monoclonal (Fws>={args.monoclonal_threshold})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
