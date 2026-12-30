"""Sliding-window coverage CNV scan -- a cheap, model-free evidence line.

gCNV fits a cohort read-depth model. This instead asks whether a sample's depth over a run of small
fixed windows is displaced from the reference samples of its own library-prep group.

Method, per group:
  1. mosdepth mean depth over fixed windows -> per-sample median-normalise -> log2, with optional
     GC correction.
  2. Per-sample dispersion over the control windows. The least noisy samples form the reference
     set that defines the null; noisier samples are still scored.
  3. Control windows that are stable among the reference samples are averaged to give each
     sample's baseline, which is subtracted. Evenly covered groups are also denoised (SVD).
  4. Genome-wide scan: sliding mean (or median) over `tiles` windows, then z per window position.
     A run past +/-`z_call` that covers at least `min_span` bp is a segment.
  5. Known loci: z of the mean log2 ratio over each catalogued footprint.

Runs are called rather than single windows because a segmental event is coherent across
consecutive windows and noise is not.

The reference set comes from coverage alone, so a list of CNV-negative samples is optional
(--neutral-samples). Medians and MADs tolerate a minority of carriers.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import sys
from pathlib import Path

import numpy as np

from pf_cnv import blockbed

from pf_cnv.cluster import build_matrix, normalise
from pf_cnv.coords import interval0


def _open(fn):
    fn = str(fn)
    return gzip.open(fn, "rt") if fn.endswith(".gz") else open(fn)


def read_bed(fn) -> dict[str, list[tuple[int, int]]]:
    """BED -> {chrom: [(start, end), ...]}, comment lines skipped."""
    out: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    with _open(fn) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            out[f[0]].append((int(f[1]), int(f[2])))
    for c in out:
        out[c].sort()
    return dict(out)


def read_bed_named(fn) -> dict[str, list[tuple[int, int, str]]]:
    """BED -> {chrom: [(start, end, name), ...]}. Without a column 4, the name is the coordinates.

    In an artifact blacklist the name is the reason, which is reported for each dropped candidate.
    """
    out: dict[str, list[tuple[int, int, str]]] = collections.defaultdict(list)
    with _open(fn) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            name = f[3] if len(f) > 3 and f[3] else f"{f[0]}:{f[1]}-{f[2]}"
            out[f[0]].append((int(f[1]), int(f[2]), name))
    for c in out:
        out[c].sort()
    return dict(out)


def mad(x: np.ndarray, axis: int = 0) -> np.ndarray:
    """Median absolute deviation, the spread used throughout (robust to carriers)."""
    m = np.median(x, axis=axis, keepdims=True)
    return np.median(np.abs(x - m), axis=axis)


def window_index(windows: list[tuple]) -> dict[str, list[tuple[int, int, int]]]:
    """{chrom: [(start, end, column), ...]} in coordinate order."""
    by: dict[str, list[tuple[int, int, int]]] = collections.defaultdict(list)
    for j, (c, s, e) in enumerate(windows):
        by[c].append((s, e, j))
    for c in by:
        by[c].sort()
    return dict(by)


def overlapping_columns(by_chrom, bed) -> list[int]:
    """Columns of every window overlapping any interval in `bed`."""
    cols: set[int] = set()
    for chrom, spans in bed.items():
        wins = by_chrom.get(chrom)
        if not wins:
            continue
        starts = [w[0] for w in wins]
        for a, b in spans:
            i = max(np.searchsorted(starts, a) - 2, 0)
            for s, e, j in wins[i:]:
                if s >= b:
                    break
                if e > a:
                    cols.add(j)
    return sorted(cols)


def group_centroid(sub) -> np.ndarray:
    """A group's coverage-bias profile: the median member log-ratio per window.

    Same definition as cluster.centroids() (all members, all windows), recomputed here so the donor
    search does not depend on the centroids file. Do not restrict it to reference samples or to
    control windows: the first makes the median noisy in small groups, and the second drops the
    windows where prep bias is most visible. A CNV covers too few windows to affect the profile.
    """
    return np.nanmedian(sub, axis=0)


def pick_donor(centroids, ref_counts, recipient, min_similarity, min_donor_ref):
    """Best donor group for `recipient` as (group, correlation), or None.

    A donor needs at least `min_donor_ref` reference samples of its own and a profile correlation
    of at least `min_similarity`. Never pick a donor by size alone: calling uses a fixed z, and
    references with a different bias can inflate every z in the recipient.
    """
    me = centroids.get(recipient)
    if me is None:
        return None
    best = None
    for g, c in centroids.items():
        if g == recipient or ref_counts.get(g, 0) < min_donor_ref:
            continue
        ok = np.isfinite(me) & np.isfinite(c)
        if ok.sum() < 100:
            continue
        a, b = me[ok], c[ok]
        if a.std() == 0 or b.std() == 0:
            continue
        r = float(np.corrcoef(a, b)[0, 1])
        if r >= min_similarity and (best is None or r > best[1]):
            best = (g, r)
    return best


def track_columns(by_chrom, n_windows, fine_cols, bed=None, genome=False) -> list[int]:
    """Window columns the per-window track covers.

    The default is the call regions plus their pad, because a genome-wide track has n_samples x
    n_windows rows. `bed` names other regions and takes priority. `genome` takes every window, as
    does a run with no call regions.
    """
    if bed is not None:
        return sorted(overlapping_columns(by_chrom, bed))
    if genome or not fine_cols:
        return list(range(n_windows))
    return sorted(fine_cols)


def classify_sample_qc(disp, max_disp: float, marginal_disp: float, outlier_z: float):
    """Per-sample noise tier within one group: pass / marginal / noisy. Returns (tiers, z).

    The counterpart of genotype.py's coverage_qc, computed from covscan's own dispersion so it needs
    no gCNV output.

    The absolute thresholds keep a tier's meaning the same in every cohort; a purely relative rule
    would pass most of a uniformly noisy one. The outlier arm (`z`, MADs above the group median) then
    catches a sample far noisier than its own group. integrate decides which tiers count as evidence.
    """
    med = float(np.median(disp))
    spread = float(mad(disp))
    z = (disp - med) / spread if spread > 0 else np.zeros_like(disp)
    out = np.where(
        (disp > max_disp) | (z > outlier_z), "noisy",
        np.where(disp > marginal_disp, "marginal", "pass"),
    )
    return out.astype(object), z


def null_weight(n_ref: int, full: int) -> float:
    """How much of a full null this group has, as a 0-1 weight: n_ref / full, capped at 1.

    The continuous companion to classify_null_quality, so downstream can choose its own cut or scale
    confidence instead of inheriting a step.
    """
    return round(min(1.0, n_ref / float(full)) if full > 0 else 0.0, 3)


def classify_null_quality(n_ref: int, full: int, provisional: int) -> str:
    """How far a group's null can be trusted, by reference count: full / provisional / unusable.

    More references mainly improve specificity. With too few, the null is not meaningful at all.
    """
    if n_ref >= full:
        return "full"
    if n_ref >= provisional:
        return "provisional"
    return "unusable"


def sample_dispersion(lr: np.ndarray, cols=None) -> np.ndarray:
    """Per-sample median absolute distance from the group's per-window median, over `cols`.

    Pass one prep group at a time. Across preps this reflects library prep, not noise.
    """
    x = lr if cols is None else lr[:, cols]
    return np.median(np.abs(x - np.median(x, axis=0)), axis=1)


def reference_samples(disp: np.ndarray, max_disp: float, min_frac: float, min_n: int,
                      neutral: "np.ndarray | None" = None, neutral_floor: int = 10):
    """Boolean mask of the samples that define the null, within one group.

    Samples at or below `max_disp` qualify, so the setting means the same thing across cohorts. If
    that leaves too few (a uniformly noisy group), the cleanest `min_frac` are used instead, and at
    least `min_n` where the group is that large.

    Dispersion measures how clean a library is, not whether it carries an event, so it does not keep
    carriers out of the null. `neutral` (optional) is a mask of samples known not to carry a CNV at
    the loci being scored. When at least `neutral_floor` of the selected samples are neutral (or the
    target size, if that is smaller), only those are used: a small clean null beats a large one
    containing carriers. Below the floor the dispersion-based set is kept, because a handful of
    samples cannot estimate a spread.
    """
    n = len(disp)
    ref = disp <= max_disp
    # `min_n` applies only where the group can supply it. Using min(min_n, n) instead would select
    # every sample of a small group, carriers and noisy libraries included.
    want = max(int(round(n * min_frac)), 1)
    if min_n <= n:
        want = max(want, min_n)
    if ref.sum() < want:
        ref = disp <= np.sort(disp)[want - 1]
    if neutral is not None:
        clean = ref & neutral
        if clean.sum() >= min(want, max(neutral_floor, 2)):
            return clean
    return ref


def stable_control_columns(lr, ref, cols, max_disp: float) -> list[int]:
    """Control windows whose MAD among the reference samples is at most `max_disp`."""
    if not cols:
        return []
    d = mad(lr[ref][:, cols])
    return [c for c, v in zip(cols, d) if v <= max_disp]


def subtelomeric_integrity(lr, windows, base, terminal_bp: int = 70000) -> np.ndarray:
    """Per-sample coverage at contig ends: median over contigs of the mean log2 ratio there.

    Uses the last `terminal_bp` of scanned sequence on each contig. Separates a real subtelomeric
    deletion, which touches one or two chromosome ends, from a degraded library, which loses coverage
    at all of them: the median across contigs moves only for the latter. Library prep shifts the
    value, so judge it per group rather than against a fixed cut.
    """
    by = window_index(windows)
    per_contig = []
    for _chrom, wins in by.items():
        last = max(w[1] for w in wins)
        cols = [w[2] for w in wins if w[1] > last - terminal_bp]
        if cols:
            per_contig.append(lr[:, cols].mean(axis=1) - base)
    if not per_contig:
        return np.zeros(lr.shape[0])
    return np.median(np.vstack(per_contig), axis=0)


def lag1_autocorr(lr: np.ndarray) -> np.ndarray:
    """Per-sample lag-1 autocorrelation of the log2 coverage profile, a measure of evenness.

    Selective WGA primes at fixed motifs, so its coverage rises and falls in waves spanning many
    windows, and adjacent windows track each other. WGS coverage is closer to independent between
    windows. The statistic describes the profile's shape, not its depth.
    """
    a = lr[:, :-1]
    b = lr[:, 1:]
    am = a.mean(axis=1, keepdims=True)
    bm = b.mean(axis=1, keepdims=True)
    num = ((a - am) * (b - bm)).sum(axis=1)
    den = np.sqrt(((a - am) ** 2).sum(axis=1) * ((b - bm) ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / den, np.nan)


def classify_coverage(median_autocorr: float, hi: float, lo: float) -> str:
    """swga_like / uniform / unknown for one group.

    Named for the coverage pattern, not the protocol: sWGA is the usual cause of uneven coverage,
    but a degraded library or heavy duplication can look the same, and downstream steps depend on
    the unevenness, whatever produced it.

    Classified per group because prep is a property of the batch and a group median is robust to
    outliers. Values between `lo` and `hi` are unknown rather than forced to a side.
    """
    if np.isnan(median_autocorr):
        return "unknown"
    if median_autocorr >= hi:
        return "swga_like"
    if median_autocorr <= lo:
        return "uniform"
    return "unknown"


def svd_denoise(lr, ref, fit_cols, k: int):
    """Remove the top-k shared sample-level components.

    Components are fitted on the control columns only and then projected out of every column, so a
    recurrent CNV cannot define a component and be subtracted as one.

    They are eigenvectors of the samples x samples Gram matrix, which is much cheaper than a full SVD
    when there are far fewer samples than windows.
    """
    if k <= 0 or not fit_cols:
        return lr
    X = lr[:, fit_cols]
    X = np.nan_to_num(X - np.median(X[ref], axis=0), nan=0.0, posinf=0.0, neginf=0.0)
    g = X @ X.T
    w, v = np.linalg.eigh(g)                      # ascending
    kk = int(min(k, (w > 1e-9).sum()))
    if kk <= 0:
        return lr
    U = v[:, -kk:]                                # orthonormal sample-space basis
    R0 = np.nan_to_num(lr, nan=0.0, posinf=0.0, neginf=0.0)
    return lr - U @ (U.T @ R0)


def window_gc(fasta: str, windows) -> np.ndarray:
    """GC fraction per window from a reference FASTA. NaN where the window is all-N/absent."""
    import pysam
    gc = np.full(len(windows), np.nan)
    with pysam.FastaFile(fasta) as fa:
        have = set(fa.references)
        for i, (chrom, s, e) in enumerate(windows):
            if chrom not in have:
                continue
            seq = fa.fetch(chrom, s, e).upper()
            n = seq.count("A") + seq.count("C") + seq.count("G") + seq.count("T")
            if n:
                gc[i] = (seq.count("G") + seq.count("C")) / n
    return gc


def gc_correct(lr: np.ndarray, gc: np.ndarray, n_bin: int = 20, min_bin: int = 50,
               fit_cols=None) -> np.ndarray:
    """Remove each sample's own GC-vs-log2ratio trend. Returns a corrected copy.

    GC bias is a per-sample property of the library, so subtracting a baseline shared by the group
    cannot remove it. It is corrected before the group baseline and the SVD.

    Uses binned medians, which need no smoothing parameter. Bins are GC quantiles, so each holds a
    similar number of windows; a fixed grid would put most P. falciparum windows in a few bins. Each
    sample's overall level is restored afterwards, so only the trend against GC is removed.

    `fit_cols` restricts the per-bin medians to those (control) windows, while the correction still
    applies everywhere. Otherwise a large amplification contributes to its own bin's median and is
    partly subtracted with the bias. A bin with fewer than `min_bin` fitting windows is left alone.
    """
    out = lr.copy()
    ok = np.isfinite(gc)
    if ok.sum() < n_bin * min_bin:
        return out
    edges = np.quantile(gc[ok], np.linspace(0, 1, n_bin + 1))
    edges = np.unique(edges)
    if len(edges) < 3:
        return out
    which = np.digitize(gc, edges[1:-1])
    which[~ok] = -1
    fit_mask = np.zeros(lr.shape[1], dtype=bool)
    if fit_cols is None:
        fit_mask[:] = True
    else:
        fit_mask[np.asarray(list(fit_cols), dtype=int)] = True
    for b in range(len(edges) - 1):
        cols = np.where(which == b)[0]
        if len(cols) == 0:
            continue
        fit = np.where((which == b) & fit_mask)[0]
        if len(fit) < min_bin:
            continue
        med = np.nanmedian(out[:, fit], axis=1)
        out[:, cols] -= med[:, None]
    # restore each sample's overall level, so only the GC shape is gone
    out -= np.nanmedian(out, axis=1)[:, None] - np.nanmedian(lr, axis=1)[:, None]
    return out


def footprint_pref(gene, z, cn, n_windows, ploidy=1, min_windows=6, z_call=4.0, mode="z"):
    """Sort key ranking the catalogued footprints at one locus for one sample; the highest wins.

    This affects calling, not only reporting: integrate reads the winning row's `call`.

    Direction comes first. A footprint pointing the wrong way (a depletion at a duplication locus) is
    evidence against the call, so it wins only when nothing points the right way, and the row then
    shows covscan disagreeing.

    `mode="z"` (default) breaks ties on |z|. An aggregate z grows with the number of windows, so this
    favours wide spans, whose copy estimate is diluted where they extend past the sample's event.

    `mode="fit"` breaks ties on the copy-estimate deviation from `ploidy`, then |z|. The best fit
    among many spans is a maximum statistic, so it favours false positives where carriers are rare.
    select_footprint() corrects for that with a margin over the runner-up.

    `min_windows` stops a span of very few windows winning on a noisy copy estimate. `z_call` is
    unused.
    """
    want_dup = not str(gene).lower().startswith("hrp")
    aligned = 1 if (z > 0) == want_dup else 0
    if mode != "fit":
        return (aligned, abs(z))
    eff = (cn - ploidy) if want_dup else (ploidy - cn)
    if not np.isfinite(eff) or n_windows < min_windows:
        eff = float("-inf")
    return (aligned, eff, abs(z))


def select_footprint(gene, zs, cns, nws, ploidy=1, min_windows=6,
                     mode="z", fit_margin=0.0):
    """Index of the footprint that becomes this sample's row at this locus, or None if there are none.

    Candidates are the footprints pointing in the locus's direction, or all of them if none do.

    `mode="z"` (default) takes the largest |z| and ignores `fit_margin`.

    `mode="fit"` takes the largest copy-estimate deviation from `ploidy`, but only when it beats the
    runner-up by at least `fit_margin` copies. The best of many spans is a maximum statistic: in a
    negative sample it is whichever span looks most altered by chance, while a real event matches one
    span clearly better than the rest. When the margin is not met the |z| winner is used, which tends
    to be a wide, diluted span and is therefore conservative.
    """
    n = len(zs)
    if n == 0:
        return None
    want_dup = not str(gene).lower().startswith("hrp")
    pool = [i for i in range(n) if (zs[i] > 0) == want_dup] or list(range(n))
    z_pick = max(pool, key=lambda i: abs(zs[i]))
    if mode != "fit" or len(pool) == 1:
        return z_pick if mode != "fit" else pool[0]

    def eff(i):
        e = (cns[i] - ploidy) if want_dup else (ploidy - cns[i])
        if not np.isfinite(e) or nws[i] < min_windows:
            return float("-inf")
        return float(e)

    ranked = sorted(pool, key=eff, reverse=True)
    best, runner = eff(ranked[0]), eff(ranked[1])
    if best == float("-inf"):
        return z_pick                      # nothing qualifies on fit
    if runner == float("-inf") or (best - runner) >= fit_margin:
        return ranked[0]                   # the winner is clearly the best fit
    return z_pick                          # ambiguous among candidates -> stay conservative


def copy_number(l2r, ploidy: int = 1, cn_max: float = 20.0):
    """Copies implied by a baseline-centred log2 ratio: cn = ploidy * 2**l2r.

    An aggregate over the whole footprint that assumes a clonal infection. A mixed infection, a
    subclonal amplification or an event covering part of the footprint gives a fractional value, so
    1.4 means "elevated", not 1.4 genomes. Clipped to [0, cn_max].
    """
    with np.errstate(over="ignore"):
        cn = ploidy * np.power(2.0, np.asarray(l2r, dtype=float))
    return np.clip(cn, 0.0, cn_max)


def depth_null(values, depth, ref_mask, n_bin: int = 15, min_bin: int = 20):
    """Depth-stratified null: interpolate centre and spread across log10-depth bins.

    The spread of a coverage ratio narrows as depth rises, so one null for a whole group is too
    strict for deep samples and too lenient for shallow ones.

    Returns (centre_fn, spread_fn, n_bins); both functions take depth. Bins are quantiles of log10
    depth with at least `min_bin` reference samples each. Values are interpolated linearly between
    bins and held constant beyond the outermost. With fewer than two usable bins the null is flat.
    """
    v = np.asarray(values, dtype=float)
    d = np.asarray(depth, dtype=float)
    ok = ref_mask & np.isfinite(v) & np.isfinite(d) & (d > 0)
    if not ok.any():
        raise ValueError("no reference sample has a finite value and depth")
    ld = np.log10(d[ok])
    rv = v[ok]

    def flat():
        m0, s0 = float(np.median(rv)), float(mad(rv))
        return (lambda x: np.full(np.shape(x), m0),
                lambda x: np.full(np.shape(x), s0), 1)

    nb = max(1, min(int(n_bin), len(rv) // min_bin))
    if nb < 2:
        return flat()
    edges = np.quantile(ld, np.linspace(0, 1, nb + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    idx = np.digitize(ld, edges[1:-1], right=True)
    rows = []
    for b in range(nb):
        m = idx == b
        if m.sum() < min_bin:
            continue
        rows.append((float(np.median(ld[m])), float(np.median(rv[m])), float(mad(rv[m]))))
    # ties in depth can collapse the quantile breaks; interpolation needs two points
    if len(rows) < 2:
        return flat()
    rows.sort()
    xs = np.array([r[0] for r in rows])
    med = np.array([r[1] for r in rows])
    sd = np.array([r[2] for r in rows])
    return (lambda x: np.interp(np.log10(np.clip(x, 1e-9, None)), xs, med),
            lambda x: np.interp(np.log10(np.clip(x, 1e-9, None)), xs, sd),
            len(rows))


def z_for_locus(dup_sep: float, z_call: float, min_headroom: float = 1.5) -> float:
    """z threshold for one locus, where a true duplication is expected at z = `dup_sep`.

    A threshold above `dup_sep` could not be met by a real event. `z_call` is used when it sits at
    least `min_headroom` below `dup_sep`. Otherwise the threshold is the midpoint `dup_sep / 2`, the
    maximum-likelihood boundary under equal priors.
    """
    return z_call if z_call <= dup_sep - min_headroom else dup_sep / 2.0


def call_two_sided(z, z_dup, z_call: float, z_below_dup: float = 2.0):
    """dup / no_dup / ambiguous, from z above the null and `z_dup` relative to the two-copy level.

    Either call needs the sample to be on the right side of both levels. Anything else is ambiguous
    and should be counted as neither positive nor negative.
    """
    is_dup = (z >= z_call) & (z_dup > -z_below_dup)
    is_neg = (z < z_call) & (z_dup <= -z_below_dup)
    return np.where(is_dup, "dup", np.where(is_neg, "no_dup", "ambiguous"))


def sliding_mean(x: np.ndarray, k: int) -> np.ndarray:
    """Mean over every run of k consecutive columns (step 1)."""
    if k <= 1:
        return x
    cs = np.cumsum(np.hstack([np.zeros((x.shape[0], 1)), x]), axis=1)
    return (cs[:, k:] - cs[:, :-k]) / k


def sliding_median(x: np.ndarray, k: int, budget_bytes: int = 300_000_000) -> np.ndarray:
    """Median over every run of k consecutive columns (step 1). Same shape as sliding_mean.

    A mean blurs a step: a window straddling a breakpoint averages event with non-event sequence, so
    called bounds sit inside the true ones. A median keeps the edge sharper and ignores a single
    spiking window, which is common in sWGA libraries.

    The strided view has n_samples x n_out x k values, so samples are processed in chunks sized from
    `budget_bytes`.
    """
    if k <= 1:
        return x
    n_out = x.shape[1] - k + 1
    chunk = max(8, int(budget_bytes // max(n_out * k * 8, 1)))
    out = np.empty((x.shape[0], n_out), dtype=float)
    for i in range(0, x.shape[0], chunk):
        sl = x[i:i + chunk]
        sw = np.lib.stride_tricks.sliding_window_view(sl, k, axis=1)
        out[i:i + chunk] = np.median(sw, axis=2)
    return out


def call_runs(z_row: np.ndarray, z_call: float, w_start, w_end, min_span: int):
    """Yield (start_idx, end_idx_inclusive, direction, peak_z) for runs past +/-z_call.

    The minimum length is a genomic span, not a window count. Neighbouring sliding windows share all
    but one tile and are almost perfectly correlated, so a count of consecutive windows is weak
    evidence.
    """
    for sign, name in ((1, "dup"), (-1, "del")):
        hit = (z_row * sign) >= z_call
        i = 0
        n = len(hit)
        while i < n:
            if not hit[i]:
                i += 1
                continue
            j = i
            while j + 1 < n and hit[j + 1]:
                j += 1
            if w_end[j] - w_start[i] >= min_span:
                seg = z_row[i : j + 1]
                yield i, j, name, float(seg.max() if sign > 0 else seg.min())
            i = j + 1


def contiguous_blocks(wins, max_gap: int):
    """Split one contig's windows into blocks separated by genomic gaps larger than max_gap.

    The window set covers only the core genome, so it has holes. Without the split, a sliding window
    could average sequence from both sides of an excluded region, and a run could join across it and
    meet min_span with no evidence for the sequence in between.
    """
    blocks, cur = [], []
    for w in wins:
        if cur and w[0] - cur[-1][1] > max_gap:
            blocks.append(cur)
            cur = []
        cur.append(w)
    if cur:
        blocks.append(cur)
    return blocks


def scan(lr, windows, base, ref, disp, tiles, z_call, min_span, max_gap: int = 1000,
         smoother: str = "mean"):
    """Per-contig sliding scan, block by contiguous block. Returns (segments, zprofile).

    segments: list of (sample_idx, chrom, start, end, direction, peak_z, n_windows)
    zprofile: {chrom: (window_starts, window_ends, z[n_samples, n_positions])}
    """
    by = window_index(windows)
    ref_disp = float(np.median(disp[ref]))
    scale = np.maximum(disp / ref_disp, 1.0) if ref_disp > 0 else np.ones_like(disp)
    segments = []
    zprofile = {}
    for chrom, all_wins in by.items():
        prof = []
        for wins in contiguous_blocks(all_wins, max_gap):
            cols = [w[2] for w in wins]
            if len(cols) < tiles:
                continue
            starts = np.array([w[0] for w in wins])
            ends = np.array([w[1] for w in wins])
            m = lr[:, cols] - base[:, None]
            a = sliding_median(m, tiles) if smoother == "median" else sliding_mean(m, tiles)
            w_start = starts[: a.shape[1]]
            w_end = ends[tiles - 1 : tiles - 1 + a.shape[1]]
            # Centre from every sample, spread from the reference samples only. The cleanest samples
            # may share a library type, so centring on them would score other libraries as variant.
            # The group median is robust while carriers are a minority.
            centre = np.median(a, axis=0)
            spread = mad(a[ref])
            # Floor a zero spread instead of making it NaN: NaN becomes z = 0 below, which reads as
            # normal however extreme the sample is. The floor scales with the block's typical spread.
            pos = spread[spread > 0]
            floor = float(np.median(pos)) * 1e-3 if pos.size else 1e-6
            spread = np.maximum(spread, floor)
            # Widen each sample's null in proportion to its own dispersion. With one shared spread,
            # noisy samples exceed the threshold genome-wide.
            z = (a - centre) / (spread[None, :] * scale[:, None])
            prof.append((w_start, w_end, z))
            for si in range(z.shape[0]):
                row = np.nan_to_num(z[si], nan=0.0)
                for i, j, direction, peak in call_runs(row, z_call, w_start, w_end, min_span):
                    segments.append((si, chrom, int(w_start[i]), int(w_end[j]),
                                     direction, peak, j - i + 1))
        if prof:
            zprofile[chrom] = (np.concatenate([p_[0] for p_ in prof]),
                               np.concatenate([p_[1] for p_ in prof]),
                               np.concatenate([p_[2] for p_ in prof], axis=1))
    return segments, zprofile


def read_manifest(fn, samples):
    """cohort_manifest.tsv (sample<TAB>cohort) -> label per sample, 'all' when absent."""
    if not fn:
        return np.array(["all"] * len(samples))
    lab = {}
    with _open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        sc, cc = ix.get("sample", 0), ix.get("cohort", 1)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(sc, cc):
                lab[f[sc]] = f[cc]
    return np.array([lab.get(s, "unassigned") for s in samples])


def read_footprints(fn):
    """breakpoints_tandem.onebased.tsv -> [(id, gene, chrom, start, end)] for rows with use=1.

    The footprint is first_breakpoint_start..second_breakpoint_end, the span the event duplicates.
    Scores should aggregate over exactly this span: a wider one dilutes the signal with single-copy
    sequence, and a narrower one leaves part of it out.
    """
    out = []
    with _open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            if f[ix["use"]].strip() != "1":
                continue
            try:
                a = int(f[ix["first_breakpoint_start"]])
                b = int(f[ix["second_breakpoint_end"]])
            except ValueError:
                continue
            out.append((f[ix["breakpoint_id"]], f[ix["target_gene"]], f[ix["chrom"]], a, b))
    return out


def aggregate_z(lr, by, base, ref, chrom, start, end, depth=None, weights=None,
                depth_bins: int = 15, weight_cap: float = 2.0):
    """Per-sample z of the mean log2 over [start,end), against the reference samples.

    At a known locus this is more sensitive than asking whether a sliding-window segment overlaps it.

    * `weights`: combine windows by information (e.g. depth) instead of averaging them flat, so a
      thinly covered window counts for less. A weight is capped at `weight_cap` times the median
      weight in the interval (0 = no cap).
    * `depth`: score against a depth-stratified null (see depth_null) instead of one centre and
      spread for the group.

    Returns (z, n_windows, null_spread, l2r). l2r is the log2 ratio relative to the null's centre, as
    copy_number() expects. z is None when no window overlaps or the spread is zero.
    """
    cols = [j for (s, e, j) in by.get(chrom, []) if e > start and s < end]
    if not cols:
        return None, 0, float("nan"), None
    sub = lr[:, cols]
    if weights is not None:
        w = np.asarray(weights, dtype=float)[cols]
        w = np.where(np.isfinite(w) & (w > 0), w, 0.0)
        # Cap the weight: in an sWGA-like sample the deepest windows are amplification peaks, which
        # would otherwise dominate.
        if weight_cap and w.any():
            w = np.minimum(w, weight_cap * float(np.median(w[w > 0])))
        v = (sub * w).sum(axis=1) / w.sum() if w.sum() > 0 else sub.mean(axis=1)
    else:
        v = sub.mean(axis=1)
    v = v - base
    if depth is not None:
        med_f, sd_f, _nb = depth_null(v, depth, ref, n_bin=depth_bins)
        centre = med_f(depth)
        spread = sd_f(depth)
        spread = np.where(np.isfinite(spread) & (spread > 0), spread, np.nan)
        raw = float(np.nanmedian(spread))
        return (v - centre) / spread, len(cols), raw, v - centre
    centre = np.median(v[ref])
    spread = float(mad(v[ref]))
    if spread <= 0:
        return None, len(cols), float("nan"), v - centre
    return (v - centre) / spread, len(cols), spread, v - centre


def discover_footprints(segments, n_samples, direction="dup", bin_bp=1000,
                        min_frac=0.05, join_bins=2, bounds_tol=10000, min_cluster=2):
    """Candidate footprints from recurrence across the cohort, without known breakpoints.

    Bins carrying a segment in at least `min_frac` of samples (and at least 2) are joined into
    regions. The segments in a region are then grouped by bounds that agree within `bounds_tol`, and
    each group of at least `min_cluster` gives one candidate, at its median start and end. Grouping
    keeps distinct breakpoints at one locus apart (common at MDR1 and plasmepsin); a single consensus
    would describe a span no sample has.

    Returns [(chrom, start, end, peak_bin_count, n_segments)].
    """
    segs = [s for s in segments if s[4] == direction]
    cov = collections.Counter()
    for _si, chrom, a, b, _d, _pk, _n in segs:
        for x in range(a // bin_bp, (b // bin_bp) + 1):
            cov[(chrom, x)] += 1
    floor = max(2, int(round(min_frac * n_samples)))
    by_chrom = collections.defaultdict(list)
    for (chrom, x), c in cov.items():
        if c >= floor:
            by_chrom[chrom].append((x, c))

    regions = []
    for chrom, v in by_chrom.items():
        v.sort()
        run = []
        for x, c in v:
            if run and x - run[-1][0] <= join_bins:
                run.append((x, c))
            else:
                if run:
                    regions.append((chrom, run[0][0] * bin_bp, (run[-1][0] + 1) * bin_bp,
                                    max(c for _x, c in run)))
                run = [(x, c)]
        if run:
            regions.append((chrom, run[0][0] * bin_bp, (run[-1][0] + 1) * bin_bp,
                            max(c for _x, c in run)))

    out = []
    for chrom, ra, rb, peak in regions:
        members = [(a, b) for _si, c, a, b, _d, _pk, _n in segs
                   if c == chrom and b > ra and a < rb]
        for cl in _cluster_bounds(members, bounds_tol):
            if len(cl) < min_cluster:
                continue
            a = int(np.median([x[0] for x in cl]))
            b = int(np.median([x[1] for x in cl]))
            if b > a:
                out.append((chrom, a, b, peak, len(cl)))
    return out


def _cluster_bounds(members, tol):
    """Group segments whose start and end both agree within `tol`: one group per breakpoint pair."""
    clusters = []
    for a, b in sorted(members):
        for cl in clusters:
            ca = np.median([x[0] for x in cl])
            cb = np.median([x[1] for x in cl])
            if abs(a - ca) <= tol and abs(b - cb) <= tol:
                cl.append((a, b))
                break
        else:
            clusters.append([(a, b)])
    return clusters


def separation_score(z, z_call, min_spread: float = 1.0):
    """How cleanly a candidate splits a subgroup off, without truth labels. Returns (score, n_called).

    Score = (median z of the called samples - median z of the rest) / (spread of the rest). A real
    recurrent CNV is bimodal, with a subset well above threshold and everyone else near 0. An artifact
    tends to give a continuum, which scores low.
    """
    hi = z >= z_call
    if hi.sum() == 0 or hi.sum() == len(z):
        return 0.0, int(hi.sum())
    rest = z[~hi]
    # Floor the denominator. The inputs are z-scores, so the background spread is about 1; a much
    # smaller one is a collapsed background and would inflate the score.
    spread = max(float(mad(rest)), min_spread)
    return float((np.median(z[hi]) - np.median(rest)) / spread), int(hi.sum())


def gene_depleted_windows(lr_row, cols, depth_frac: float):
    """(n windows at or below `depth_frac` of the sample median, minimum relative depth).

    A deletion means few or no reads, so relative depth is tested directly, with no null. A z over a
    wider interval would average the deleted windows with intact neighbours.

    Windows are counted rather than given as a fraction, because a deletion may remove only part of
    the gene and a fraction depends on the window step.

    `lr_row` is the sample's log2 ratio before baseline subtraction (log2 depth / sample median, GC
    corrected if enabled), so 2**lr is the relative depth.
    """
    if len(cols) == 0:
        return 0, float("nan")
    rel = np.power(2.0, np.asarray(lr_row)[cols])
    return int(np.sum(rel <= depth_frac)), float(np.min(rel))


def bound_concordance(members, a, b):
    """How well the carriers' segments agree on where the event is.

    Returns (median reciprocal overlap with [a, b), MAD of the starts, MAD of the ends), MADs in bp.
    A breakpoint-anchored event has similar bounds in every carrier, while an artifact's bounds fall
    wherever each sample's noise crosses the threshold.

    Use it to filter, not to weight the ranking: real events differ in how tight their breakpoints
    are, so weighting would demote some of them.
    """
    if len(members) < 2:
        return float("nan"), float("nan"), float("nan")
    st = np.array([m[2] for m in members], dtype=float)
    en = np.array([m[3] for m in members], dtype=float)
    rec = []
    for m in members:
        inter = max(0, min(m[3], b) - max(m[2], a))
        rec.append(min(inter / max(m[3] - m[2], 1), inter / max(b - a, 1)))
    return float(np.median(rec)), float(mad(st)), float(mad(en))


def merge_scales(cands, annulus_z, keep_larger_frac: float = 0.5):
    """Collapse nested candidates from different scan scales, keeping the better-supported extent.

    A wide and a narrow pass can disagree in two ways:

    * the event is narrow and the wide pass included intact flanks, so the narrow extent is right;
    * the event is wide but weak and the narrow pass found a strong sub-region, so the wide extent is
      right.

    The narrow candidate has the stronger signal in both cases, so signal strength cannot decide.
    Instead the annulus (inside the wide candidate, outside the narrow one) is scored, and the wide
    extent is kept when the annulus is elevated too.

    `annulus_z(chrom, wide_a, wide_b, narrow_a, narrow_b, carriers)` must return the median z of the
    carriers over the annulus, or None.
    """
    out = []
    for c in sorted(cands, key=lambda x: -abs(x["sep"])):
        nested = None
        for k in out:
            if k["chrom"] != c["chrom"] or k["dir"] != c["dir"]:
                continue
            if c["a"] >= k["a"] and c["b"] <= k["b"]:
                nested = ("inner", k); break
            if k["a"] >= c["a"] and k["b"] <= c["b"]:
                nested = ("outer", k); break
        if nested is None:
            out.append(c); continue
        rel, kept = nested
        wide, narrow = (c, kept) if rel == "outer" else (kept, c)
        za = annulus_z(wide["chrom"], wide["a"], wide["b"], narrow["a"], narrow["b"],
                       narrow.get("carriers", ()))
        # an elevated annulus means the event extends that far; otherwise keep the narrow bounds
        if za is not None and abs(za) >= keep_larger_frac * abs(narrow["sep"]):
            if kept is narrow:
                out[out.index(kept)] = wide
        else:
            if kept is wide:
                out[out.index(kept)] = narrow
    return out


def dedupe_candidates(cands, key_chrom, key_a, key_b, key_dir, frac: float = 0.5):
    """Drop a candidate that reciprocally overlaps an already-kept (higher-ranked) one.

    One broad locus can give several overlapping candidates at offset bounds. `cands` must already be
    in rank order, best first.
    """
    kept = []
    for c in cands:
        dup = False
        for k in kept:
            if key_chrom(k) != key_chrom(c) or key_dir(k) != key_dir(c):
                continue
            inter = max(0, min(key_b(k), key_b(c)) - max(key_a(k), key_a(c)))
            if inter and min(inter / max(key_b(k) - key_a(k), 1),
                             inter / max(key_b(c) - key_a(c), 1)) >= frac:
                dup = True
                break
        if not dup:
            kept.append(c)
    return kept


def genes_overlapped(chrom, a, b, creg):
    """Genes whose body the candidate overlaps.

    Kept separate from footprint_capture(): a catalogued footprint can extend tens of kb from its
    gene, so overlapping the footprint does not mean the gene is affected.
    """
    return sorted({g for g, c, _ca, _cb, gs, ge in creg
                   if c == chrom and b > gs and a < ge})


def footprint_capture(chrom, a, b, known):
    """Best (footprint_id, gene, fraction of that footprint the candidate covers).

    Reported beside the gene-body overlap: a candidate covering much of a catalogued event is worth
    following up even when it misses the gene itself.
    """
    best = None
    for fid, gene, kc, ka, kb in known:
        if kc != chrom or kb <= a or ka >= b:
            continue
        inter = max(0, min(kb, b) - max(ka, a))
        frac = inter / max(kb - ka, 1)
        if best is None or frac > best[2]:
            best = (fid, gene, frac)
    return best or ("", "", 0.0)


def classify_novelty(chrom, a, b, known, tol):
    """(novelty, footprint_id, gene) for a discovered footprint, against the closest catalogued one.

    known: both bounds are within `tol` of it. novel_boundary: overlaps it with different bounds, as a
    new breakpoint at a known locus does. novel_locus: overlaps no catalogued footprint.
    """
    best = None
    for fid, gene, kc, ka, kb in known:
        if kc != chrom or kb <= a or ka >= b:
            continue
        err = max(abs(ka - a), abs(kb - b))
        if best is None or err < best[0]:
            best = (err, fid, gene)
    if best is None:
        return "novel_locus", "", ""
    err, fid, gene = best
    return ("known" if err <= tol else "novel_boundary"), fid, gene


def read_dup_l2r(fn) -> dict[str, float]:
    """Optional per-gene `dup_l2r` column in call_regions.onebased.tsv -> {gene: l2r}.

    `dup_l2r` is the expected log2 ratio of the event. It sets dup_sep and so the locus threshold, and
    it can differ between loci because typical copy numbers do. A blank cell means the global default.

    Estimate it from confirmed carriers only. Samples that are merely above z_call include false
    positives, which pull the estimate down.
    """
    out: dict[str, float] = {}
    with _open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if "dup_l2r" not in hdr:
            return out
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0] or ix["dup_l2r"] >= len(f):
                continue
            v = f[ix["dup_l2r"]].strip()
            if v:
                out[f[ix["gene"]]] = float(v)
    return out


def read_extra_regions(fn):
    """assets/extra_regions.onebased.tsv -> (call_region rows, synthetic footprint rows) for covscan.

    Add-on loci that are not call_regions.onebased.tsv entries: scored by covscan (and hetblock) but
    never given a gCNV interval, a naivecov footprint, an Fws exclusion or a `final_call` row of their
    own. The `lines` column is a comma-separated opt-in (this reader takes rows naming `covscan`); a
    row with no `lines` is taken by every consumer.

    For these loci the region is the event span, so each row also gives a footprint over
    call_start..call_end. Scoring the whole span can detect a diffuse event whose per-sample segments
    scatter too much for recurrence-based discovery.
    """
    regions, footprints = [], []
    with _open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0] or f[0].startswith("#"):
                continue
            lines_ = f[ix["lines"]].strip() if "lines" in ix and len(f) > ix["lines"] else ""
            if lines_ and "covscan" not in {x.strip() for x in lines_.split(",")}:
                continue
            gene, chrom = f[ix["gene"]], f[ix["chrom"]]
            a, b = int(f[ix["call_start"]]), int(f[ix["call_end"]])
            regions.append((gene, chrom, a, b,
                            int(f[ix["gene_start"]]), int(f[ix["gene_end"]])))
            footprints.append((f"{gene}_span", gene, chrom, a, b))
    return regions, footprints


def read_call_regions(fn):
    """call_regions.onebased.tsv -> [(gene, chrom, call_start, call_end, gene_start, gene_end)]."""
    out = []
    with _open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0]:
                continue
            out.append((f[ix["gene"]], f[ix["chrom"]],
                        int(f[ix["call_start"]]), int(f[ix["call_end"]]),
                        int(f[ix["gene_start"]]), int(f[ix["gene_end"]])))
    return out


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--regions", nargs="+", required=True,
                   help="mosdepth *.regions.bed.gz over the covscan windows (dir, glob, or files)")
    p.add_argument("--control-bed", required=True,
                   help="control regions (assets/covscan_control_regions.bed or your own)")
    p.add_argument("--call-regions",
                   help="call_regions.onebased.tsv: the loci that get the fine scan and a row per "
                        "sample in <prefix>_loci.tsv")
    p.add_argument("--neutral-samples",
                   help="1-col file of sample ids known to be CNV-negative at the scored loci (the "
                        "list gCNV trains on). Each group's null prefers them, because selection is "
                        "otherwise on library dispersion alone, which does not keep carriers out. A "
                        "group with fewer than --ref-neutral-floor of them uses dispersion alone.")
    p.add_argument("--ref-neutral-floor", type=int, default=10,
                   help="minimum known-neutral samples for the null to be built from neutrals only, "
                        "even when that is fewer than --ref-min-n. A small clean null beats a large "
                        "one containing carriers.")
    p.add_argument("--extra-regions",
                   help="assets/extra_regions.onebased.tsv: add-on loci scored by covscan but absent "
                        "from call_regions.onebased.tsv, each also scored as a footprint over its own "
                        "span. Rows opt in via the `lines` column. Use for an event whose per-sample "
                        "bounds scatter too much for the recurrence-based discovery pass.")
    p.add_argument("--footprints",
                   help="breakpoints_tandem.onebased.tsv: event spans to score by aggregate. The span "
                        "the event duplicates gives a stronger signal than the call window or the "
                        "gene body.")
    p.add_argument("--discover", action="store_true",
                   help="also derive recurrent footprints from the cohort itself and rank them by "
                        "how cleanly they split a subgroup off, to find new breakpoints at known "
                        "loci and new loci")
    p.add_argument("--discover-tiles", type=int, default=15,
                   help="windows per sliding window for the discovery scan only. Smaller than "
                        "--tiles, which favours specificity and can miss weak events. 0 uses --tiles.")
    p.add_argument("--discover-min-span", type=int, default=12000,
                   help="bp a run must cover in the discovery scan; 0 uses --min-span")
    p.add_argument("--median-callable", action="store_true", default=True,
                   help="keep a window when its median depth across samples reaches "
                        "--min-window-depth, instead of requiring --min-callable-frac of samples to "
                        "reach it (default on). The fraction rule drops windows that a common "
                        "deletion leaves uncovered, so the locus has no data and looks negative.")
    p.add_argument("--no-median-callable", dest="median_callable", action="store_false",
                   help="use the fraction rule instead (see --median-callable)")
    p.add_argument("--segment-del-telomere-dist", type=int, default=150000,
                   help="a gene qualifies for --segment-del-reach only when it lies within this "
                        "distance of the nearer end of the contig's scanned sequence, because the "
                        "reach assumes the deletion continues to the telomere. The region-class file "
                        "is not used: the hrp2 and hrp3 regions are labelled `Core` there.")
    p.add_argument("--segment-del-reach", type=int, default=5000,
                   help="bp by which a deletion segment may stop short of a subtelomeric gene and "
                        "still count, on the interior-facing side only. A segment approaching from "
                        "the interior may continue to the telomere, but one lying beyond the gene "
                        "leaves it intact.")
    p.add_argument("--depth-pseudocount", type=float, default=0.0,
                   help="form (depth + c)/(median + c) instead of flooring the ratio. The ratio is "
                        "always positive, so nothing is imputed, and a zero-depth window counts as "
                        "stronger evidence of deletion in a deeper sample. Takes precedence over "
                        "--zero-floor-ratio. 0 = off.")
    p.add_argument("--zero-floor-ratio", type=float, default=0.05,
                   help="floor the depth/median ratio at this value (0.05 is log2 -4.3). Without a "
                        "floor, a zero-depth window (a complete deletion) becomes missing and is "
                        "imputed with the column mean, so it reads as normal. 0 disables the floor.")
    p.add_argument("--overlap-stride", type=int, default=1,
                   help="for coverage built with overlapping windows: use every Nth window for the "
                        "footprint aggregate, the coarse scan and discovery, while the per-locus fine "
                        "scan keeps every window. At step = size/2, stride 2 gives the "
                        "non-overlapping window set. Normalisation, GC correction and baselines "
                        "still use all windows, so results can differ from a non-overlapping run.")
    p.add_argument("--window-size", type=int,
                   help="window width used to build the coverage (for --tiles rescaling only)")
    p.add_argument("--window-step", type=int,
                   help="window start spacing used to build the coverage. When it is smaller than "
                        "--window-size the windows overlap, so --tiles/--fine-tiles/--discover-"
                        "tiles are rescaled automatically to hold the same genomic span.")
    p.add_argument("--discover-smoother", choices=("mean", "median"),
                   help="smoother for the discovery scan only (default: --smoother). A median "
                        "sharpens per-sample calls on overlapping windows but can lose a real "
                        "recurrent locus from discovery.")
    p.add_argument("--smoother", choices=("mean", "median"), default="mean",
                   help="how consecutive windows are combined in the sliding scan. A mean blurs step "
                        "edges; a median preserves them and ignores a single spiking window, which "
                        "is common in sWGA libraries, but is slower.")
    p.add_argument("--segment-del-depth-frac", type=float, default=0.10,
                   help="a gene window counts as deleted when its depth is at or below this fraction "
                        "of the sample median. With --segment-del-min-windows, this decides whether a "
                        "deletion segment that stops short of a gene is admitted.")
    p.add_argument("--segment-del-min-windows", type=int, default=1,
                   help="how many of the gene's windows must sit at deletion-level depth. A count, "
                        "not a fraction, because a deletion may remove only part of the gene. 0 "
                        "disables the depth test and falls back to --segment-del-gap-z.")
    p.add_argument("--segment-del-gap-z", type=float, default=3.0,
                   help="used when --segment-del-min-windows is 0: a deletion segment stopping short "
                        "of the gene is admitted only if the sequence it would cross (segment end "
                        "through the gene) is itself depleted to this z. Less reliable when the "
                        "breakpoint is close to the gene, because that sequence is then mostly intact.")
    p.add_argument("--segment-gene-tol", type=int, default=500,
                   help="bp of tolerance when matching a segment to a gene. A duplication must span "
                        "the whole gene body; a deletion need only touch part of it. A window "
                        "straddling a breakpoint averages event with non-event sequence, so called "
                        "bounds can sit slightly inside the true ones.")
    p.add_argument("--max-window-gap", type=int, default=1000,
                   help="a genomic gap larger than this breaks the scan into separate blocks, so "
                        "windows and runs do not bridge regions missing from the core-only window "
                        "set")
    p.add_argument("--discover-scales",
                   help="comma-separated tile counts for multi-scale discovery, e.g. '15,40,80'. "
                        "Wide windows detect weaker events and narrow windows place breakpoints more "
                        "precisely. --discover-min-span is scaled by the same ratio. Nested "
                        "candidates from different scales are merged (see merge_scales). Default: "
                        "the single --discover-tiles pass.")
    p.add_argument("--discover-annulus-frac", type=float, default=0.5,
                   help="a wide candidate keeps its extent when the annulus it adds carries at "
                        "least this fraction of the narrow candidate's separation")
    p.add_argument("--discover-dedupe-frac", type=float, default=0.5,
                   help="collapse candidates overlapping an already-kept one by this reciprocal "
                        "fraction; 0 disables")
    p.add_argument("--discover-min-concordance", type=float, default=0.0,
                   help="drop candidates whose carriers disagree on bounds below this median "
                        "reciprocal overlap (see bound_concordance). 0 reports everything. Real "
                        "events with loose breakpoints can also be dropped, so check that known loci "
                        "survive before using it.")
    p.add_argument("--discover-bin", type=int, default=1000)
    p.add_argument("--discover-bounds-tol", type=int, default=10000,
                   help="bp within which two carriers' segment bounds count as the same breakpoint. "
                        "A locus can carry several distinct events in one cohort (MDR1, plasmepsin); "
                        "merging them would describe a span no sample has.")
    p.add_argument("--discover-min-frac", type=float, default=0.05,
                   help="a bin must carry a segment in this fraction of samples to seed a candidate")
    p.add_argument("--novel-tol", type=int, default=15000,
                   help="bp a discovered bound may differ from a catalogued one and still count as "
                        "the same event; beyond it the candidate is flagged novel_boundary")
    p.add_argument("--tiles", type=int, default=20, help="windows per sliding window")
    p.add_argument("--z-call", type=float, default=4.0, help="|z| threshold")
    p.add_argument("--min-span", type=int, default=20000,
                   help="bp a supra-threshold run must cover to be called (>= ~2x the "
                        "sliding-window width; window count is not a useful unit because "
                        "step-1 windows are near-perfectly correlated)")
    p.add_argument("--ref-max-disp", type=float, default=0.35,
                   help="per-sample dispersion above which a sample cannot define the null")
    p.add_argument("--ref-min-frac", type=float, default=0.25)
    p.add_argument("--ref-min-n", type=int, default=50)
    p.add_argument("--fine-tiles", type=int, default=8,
                   help="windows per sliding window for the targeted call-region pass")
    p.add_argument("--fine-min-span", type=int, default=6000)
    p.add_argument("--fine-pad", type=int, default=20000,
                   help="bp of padding around each call region for the fine pass")
    p.add_argument("--cohort-manifest",
                   help="cohort_manifest.tsv (sample<TAB>cohort) from pf_cnv.cluster. Nulls are "
                        "built per group; without it the whole cohort is one group, which is "
                        "only safe when every sample shares a library prep.")
    p.add_argument("--min-group-n", type=int, default=20,
                   help="groups smaller than this are pooled together")
    p.add_argument("--control-max-disp", type=float, default=0.25,
                   help="drop control windows whose MAD among the group's reference samples exceeds "
                        "this")
    p.add_argument("--no-depth-null", dest="depth_null", action="store_false",
                   help="use one centre/spread per group instead of a depth-stratified null")
    # Off by default: in an sWGA-like sample the deepest windows are the amplification peaks, so
    # depth weighting emphasises the artifact.
    p.add_argument("--depth-weight", dest="depth_weight", action="store_true",
                   help="weight footprint windows by depth instead of averaging flat")
    p.add_argument("--depth-weight-cap", type=float, default=2.0,
                   help="cap each window's weight at this multiple of the footprint's median "
                        "window depth; 0 disables the cap (raw depth weighting)")
    p.add_argument("--gc-fasta",
                   help="reference FASTA. Enables per-sample GC correction: the AT-rich P. falciparum "
                        "genome makes coverage GC-sensitive, and the bias is a per-sample library "
                        "property that the shared group baseline cannot remove.")
    p.add_argument("--gc-bins", type=int, default=20,
                   help="GC quantile bins for the correction")
    p.add_argument("--gc-min-bin", type=int, default=50,
                   help="minimum windows per GC bin; below it the bin is left uncorrected")
    p.add_argument("--gc-fit-controls", action="store_true",
                   help="fit the GC trend on control windows only, so a large amplification does not "
                        "help set the bin median that is subtracted from it. Useful where "
                        "amplifications are common; otherwise fitting on all windows removes more of "
                        "the trend.")
    p.add_argument("--ploidy", type=int, default=1,
                   help="baseline copies for cn_est (1 for the haploid blood-stage genome)")
    p.add_argument("--footprint-rank", choices=("z", "fit"), default="z",
                   help="how the per-sample footprint is chosen at a locus with several catalogued "
                        "spans. 'z' takes the largest |z|. 'fit' ranks on the copy-estimate deviation "
                        "and requires --footprint-fit-margin over the runner-up, else it falls back "
                        "to the z winner; see select_footprint().")
    p.add_argument("--footprint-fit-margin", type=float, default=0.0,
                   help="with --footprint-rank fit, copies by which the best-fitting span must beat "
                        "the runner-up before its verdict is taken (0 = no correction, pure argmax)")
    p.add_argument("--emit-footprints", action="store_true",
                   help="also write <prefix>_footprints.tsv.gz: every (sample, gene, footprint) row "
                        "before selection, so a selection rule can be scored offline")
    p.add_argument("--footprint-rank-min-windows", type=int, default=6,
                   help="a footprint below this many windows cannot win the per-sample footprint "
                        "selection on fit (guards against a noisy cn_est)")
    p.add_argument("--svd-mode", choices=("auto", "always", "never"), default="auto",
                   help="auto = denoise only groups whose coverage_class is 'uniform'. In unevenly "
                        "covered groups denoising can inflate every z.")
    p.add_argument("--svd-k", type=int, default=5,
                   help="remove this many shared sample-level components, fitted on control windows "
                        "only so a recurrent CNV cannot define a component and then be subtracted as "
                        "one. 0 = off.")
    p.add_argument("--depth-bins", type=int, default=15,
                   help="log10-depth quantile bins for the null (falls back to flat if too few "
                        "reference samples per bin)")
    # Off by default: the samples above z_call include false positives, which pull the empirical level
    # down.
    p.add_argument("--empirical-dup-level", dest="empirical_dup_level", action="store_true",
                   help="set the dup level from the median z of elevated samples rather than "
                        "dup_l2r / null spread")
    p.add_argument("--dup-level-min-n", type=int, default=10,
                   help="elevated samples needed before the empirical dup level is trusted")
    p.add_argument("--dup-l2r", type=float, default=0.9,
                   help="expected log2 ratio of the event, used for dup_sep and hence the per-locus "
                        "threshold. 0.9 is close to a 1->2 copy change; raise it where amplifications "
                        "are commonly multi-copy. A dup_l2r column in --call-regions overrides it "
                        "per locus.")
    p.add_argument("--z-below-dup", type=float, default=2.0,
                   help="a sample is a confident negative only if it also sits this far below the "
                        "two-copy level; between the two bands it is reported ambiguous")
    p.add_argument("--min-headroom", type=float, default=1.5,
                   help="headroom below dup_sep required before z_call is used as-is; otherwise "
                        "the locus threshold falls back to dup_sep/2")
    p.add_argument("--qc-max-disp", type=float, default=0.45,
                   help="dispersion above this = 'noisy' (its calls are flagged, never deleted)")
    p.add_argument("--qc-marginal-disp", type=float, default=0.35)
    p.add_argument("--qc-outlier-z", type=float, default=4.0,
                   help="also 'noisy' if this many MADs above the group's own median dispersion")
    p.add_argument("--null-full-n", type=int, default=100,
                   help="reference samples needed before a group's calls carry full weight")
    p.add_argument("--null-provisional-n", type=int, default=25,
                   help="below this the group's null is not meaningful and calls are 'unusable'")
    p.add_argument("--swga-autocorr-hi", type=float, default=0.80,
                   help="group median lag-1 autocorrelation at or above this = swga_like")
    p.add_argument("--swga-autocorr-lo", type=float, default=0.75,
                   help="at or below this = uniform; between the two = unknown")
    p.add_argument("--subtelo-terminal-bp", type=int, default=70000,
                   help="bp at the end of each contig's scanned sequence used for the integrity metric")
    p.add_argument("--subtelo-z-degraded", type=float, default=3.0,
                   help="subtelo_z at or below -this flags the sample's subtelomeres as degraded")
    p.add_argument("--min-callable-frac", type=float, default=0.9)
    p.add_argument("--min-window-depth", type=float, default=1.0)
    p.add_argument("--out-prefix", default="covscan")
    p.add_argument("--emit-windows", action="store_true",
                   help="also write the full per-sample sliding z track (large)")
    p.add_argument("--emit-track", action="store_true",
                   help="write a per-window coverage track, the analogue of gCNV's denoised copy "
                        "ratio: the per-window copy ratio, a smoothed trace and a per-window z. Shows "
                        "sub-threshold signal that the segment BED leaves out.")
    p.add_argument("--emit-track-bed",
                   help="restrict --emit-track to these regions (BED), overriding the default "
                        "scope of the call regions +/- --fine-pad.")
    p.add_argument("--rescue-small", dest="rescue_small", action="store_true", default=True,
                   help="small-cohort rescue (default on). A group with fewer than --ref-min-n "
                        "reference samples adds the reference samples of the most similar "
                        "well-powered group to its null. One-directional: the donor's own null never "
                        "sees the recipient's samples.")
    p.add_argument("--no-rescue-small", dest="rescue_small", action="store_false")
    p.add_argument("--rescue-min-similarity", type=float, default=0.7,
                   help="minimum centroid correlation between recipient and donor. Lowering it "
                        "creates false calls, because even a marginal match distorts the null; see "
                        "pick_donor()")
    p.add_argument("--rescue-min-donor-ref", type=int, default=100,
                   help="a donor must itself rest on at least this many reference samples")
    p.add_argument("--rescue-weight-cap", type=float, default=0.9,
                   help="cap on the rescued group's null_weight, so a borrowed null never reads "
                        "as good as a native full one while still clearing integrate's gate")
    p.add_argument("--artifact-blacklist",
                   help="BED of known reference-mapping artifact loci (col 4 = reason). Discovery "
                        "candidates overlapping one are dropped. Built by "
                        "bin/build_covscan_blacklist.py from per-cohort discovery runs: an artifact "
                        "tends to hold its carrier fraction across independent cohorts, which a real "
                        "segregating polymorphism does not.")
    p.add_argument("--keep-blacklisted", action="store_true",
                   help="keep blacklisted candidates, annotated in artifact_blacklist rather than "
                        "dropped, to audit the blacklist itself")
    p.add_argument("--paralog-bed",
                   help="annotate discovery candidates with the number of paralog genes they overlap, "
                        "where reads often map wrongly. An annotation, not a filter: a real event can "
                        "sit next to a paralog.")
    p.add_argument("--emit-track-genome", action="store_true",
                   help="emit the track over the whole scanned genome rather than the call regions. "
                        "Large: n_samples x n_windows rows.")
    args = p.parse_args(argv)

    files: list[str] = []
    for r in args.regions:
        pth = Path(r)
        if pth.is_dir():
            files += [str(x) for x in sorted(pth.glob("*.regions.bed.gz"))]
        elif any(ch in r for ch in "*?["):
            files += [str(x) for x in sorted(Path().glob(r))]
        else:
            files.append(r)
    if not files:
        p.error("no region files found")

    # use_median by keyword, so a new build_matrix parameter cannot silently rebind it
    samples, windows, matrix = build_matrix(files, args.min_callable_frac,
                                            args.min_window_depth,
                                            use_median=args.median_callable)

    # A sliding window of N tiles spans N*step + (window - step) bp, so overlapping windows shrink the
    # genomic span of every tile setting. Rescale to hold the span.
    if args.window_step and args.window_size and args.window_step < args.window_size:
        f = args.window_size / float(args.window_step)
        # With --overlap-stride the coarse and discovery scans run on the non-overlapping view, so
        # only the fine per-locus scan needs rescaling.
        scaled = ("fine_tiles",) if args.overlap_stride > 1 else ("tiles", "fine_tiles",
                                                                  "discover_tiles")
        for a_ in scaled:
            v = getattr(args, a_, None)
            if v:
                setattr(args, a_, int(round(v * f)))
        print(f"covscan: windows overlap (size {args.window_size}, step {args.window_step}) -- "
              f"tiles rescaled x{f:g} to hold the genomic span: tiles={args.tiles} "
              f"fine_tiles={args.fine_tiles} discover_tiles={args.discover_tiles}",
              file=sys.stderr)
    lr = normalise(matrix, min_ratio=args.zero_floor_ratio or None,
                   pseudocount=args.depth_pseudocount if args.depth_pseudocount else None)
    # from the raw counts: per-sample depth drives the depth-stratified null, per-window mean depth
    # is the optional footprint weight
    sample_depth = np.median(matrix, axis=1)
    window_depth = matrix.mean(axis=0)
    print(f"covscan: {len(samples)} samples x {len(windows)} windows", file=sys.stderr)


    # Non-overlapping view for the footprint / coarse / discovery paths. `by_flat` carries the
    # original column indices so aggregate_z still reads the full matrix; `flat_cols` is for the
    # scans, which index a submatrix.
    stride = max(1, args.overlap_stride)
    if stride > 1:
        # Stride within each contiguous block, from its first window. Every block restarts its own
        # tiling, so striding by global index would put some blocks out of phase.
        flat_cols = []
        for blk in contiguous_blocks(
                [(w[1], w[2], i) for i, w in enumerate(windows)], args.max_window_gap):
            flat_cols.extend(c for k, (_s, _e, c) in enumerate(blk) if k % stride == 0)
    else:
        flat_cols = list(range(len(windows)))
    flat_windows = [windows[i] for i in flat_cols]
    if stride > 1:
        print(f"covscan: overlap stride {stride} -- footprint/coarse/discovery use "
              f"{len(flat_windows)} of {len(windows)} windows; the fine per-locus scan keeps all",
              file=sys.stderr)
    by_flat = {c: [(s, e, flat_cols[j]) for (s, e, j) in v]
               for c, v in window_index(flat_windows).items()} if stride > 1 else None

    by = window_index(windows)
    # last scanned coordinate per contig, used to decide which side of a gene faces the telomere
    contig_len = {c: max(w[1] for w in ws) for c, ws in by.items()}
    ctrl_all = overlapping_columns(by, read_bed(args.control_bed))
    if not ctrl_all:
        print("covscan: no control windows overlap the window set -- check --control-bed",
              file=sys.stderr)
        return 1

    # Donor similarity is measured before GC correction, which removes part of what makes two prep
    # groups resemble each other.
    pre_gc_groups = read_manifest(args.cohort_manifest, samples)
    centroids = {g: group_centroid(lr[np.where(pre_gc_groups == g)[0]])
                 for g in sorted(set(pre_gc_groups))}
    # Groups below --min-group-n are pooled further down. The pool's profile is taken here too, so
    # it is compared with the donors on the same uncorrected scale.
    pre_sizes = collections.Counter(pre_gc_groups)
    pre_pooled = np.where([pre_sizes[g] < args.min_group_n for g in pre_gc_groups])[0]
    pooled_centroid = group_centroid(lr[pre_pooled]) if len(pre_pooled) else None

    # The GC trend is per-sample, so it comes off before grouping and the baseline. See gc_correct.
    if args.gc_fasta:
        gc = window_gc(args.gc_fasta, windows)
        n_gc = int(np.isfinite(gc).sum())
        pre = float(np.nanmedian(np.abs(np.corrcoef(
            np.vstack([lr[:, np.isfinite(gc)], gc[np.isfinite(gc)][None, :]]))[-1, :-1])))
        lr = gc_correct(lr, gc, args.gc_bins, args.gc_min_bin,
                        fit_cols=ctrl_all if args.gc_fit_controls else None)
        post = float(np.nanmedian(np.abs(np.corrcoef(
            np.vstack([lr[:, np.isfinite(gc)], gc[np.isfinite(gc)][None, :]]))[-1, :-1])))
        print(f"covscan: GC correction over {n_gc}/{len(windows)} windows "
              f"({args.gc_bins} bins, fitted on "
              f"{len(ctrl_all) if args.gc_fit_controls else n_gc} windows); "
              f"median |corr(log2ratio, GC)| {pre:.3f} -> {post:.3f}",
              file=sys.stderr)

    # Everything below is computed within a prep group. Coverage bias is a property of the library
    # prep, so a cohort mixing preps has no single meaningful null. Groups come from the clustering
    # manifest; without one there is a single group.
    groups = read_manifest(args.cohort_manifest, samples)
    sizes = collections.Counter(groups)
    small = {g for g, n in sizes.items() if n < args.min_group_n}
    if small:
        print(f"covscan: pooling {len(small)} group(s) below --min-group-n "
              f"({', '.join(sorted(small))})", file=sys.stderr)
        groups = np.array(["pooled" if g in small else g for g in groups])
        for g in small:
            centroids.pop(g, None)
        centroids["pooled"] = pooled_centroid

    disp = np.zeros(len(samples))
    sample_qc = np.array(["unknown"] * len(samples), dtype=object)
    disp_z = np.zeros(len(samples))
    null_quality = np.array(["unknown"] * len(samples), dtype=object)
    n_ref_of = np.zeros(len(samples), dtype=int)
    autocorr = lag1_autocorr(lr)
    covclass = np.array(["unknown"] * len(samples), dtype=object)
    subtelo = np.zeros(len(samples))
    subtelo_z = np.zeros(len(samples))
    ref = np.zeros(len(samples), dtype=bool)
    segments = []
    fine_segments = []
    # group -> (row indices, corrected matrix, zero baseline, reference mask). The footprint aggregate
    # and discovery score against the same per-group null as the scan.
    group_state = {}
    wrote_windows = False
    wrote_track = False

    # columns for the fine pass: call regions plus a pad, so a run has room to develop
    fine_cols, fine_windows = [], []
    dup_l2r_of = read_dup_l2r(args.call_regions) if args.call_regions else {}
    if dup_l2r_of:
        print(f"covscan: per-locus dup_l2r from call_regions.onebased.tsv: "
              f"{', '.join(f'{k}={v}' for k, v in sorted(dup_l2r_of.items()))}",
              file=sys.stderr)
    if args.call_regions:
        creg = read_call_regions(args.call_regions)
        pad = args.fine_pad
        fbed = collections.defaultdict(list)
        for _n, chrom, a, b, _gs, _ge in creg:
            fbed[chrom].append((max(a - pad, 0), b + pad))
        fine_cols = overlapping_columns(by, dict(fbed))
        fine_windows = [windows[c] for c in fine_cols]
        print(f"covscan: fine pass over {len(fine_cols)} windows "
              f"({len(creg)} call regions +/-{pad} bp)", file=sys.stderr)
    disc_tiles = args.discover_tiles if args.discover_tiles else args.tiles
    disc_span = args.discover_min_span if args.discover_min_span else args.min_span
    disc_scales = ([int(x) for x in args.discover_scales.split(",") if x.strip()]
                   if args.discover_scales else [])
    disc_segments = []
    disc_by_scale = {s: [] for s in disc_scales}
    ref_counts = {}
    # Known-neutral mask aligned to `samples`, or None to select references on dispersion alone.
    neutral_mask = None
    if args.neutral_samples:
        with _open(args.neutral_samples) as fh:
            neu = {ln.split("\t")[0].strip() for ln in fh
                   if ln.strip() and not ln.startswith("#")}
        neutral_mask = np.array([s in neu for s in samples], dtype=bool)
        print(f"covscan: {int(neutral_mask.sum())}/{len(samples)} samples are known-neutral "
              f"({args.neutral_samples}); per-group nulls will prefer them", file=sys.stderr)
        if not neutral_mask.any():
            print("covscan: WARNING no supplied neutral matched a sample id -- check the list; "
                  "falling back to dispersion-only reference selection", file=sys.stderr)
            neutral_mask = None
    for g in sorted(set(groups)):
        gi = np.where(groups == g)[0]
        if len(gi) < 3:
            print(f"covscan: group {g} has {len(gi)} sample(s) -- skipped", file=sys.stderr)
            continue
        sub = lr[gi]
        d = sample_dispersion(sub, ctrl_all)
        neu_g = neutral_mask[gi] if neutral_mask is not None else None
        r = reference_samples(d, args.ref_max_disp, args.ref_min_frac, args.ref_min_n, neu_g,
                              args.ref_neutral_floor)
        if neu_g is not None:
            print(f"covscan: group {g}: {int(neu_g.sum())}/{len(gi)} known-neutral; "
                  f"null uses {int(r.sum())} reference sample(s)"
                  f"{'' if (r & neu_g).sum() == r.sum() else ' -- NOT all neutral (fell back)'}",
                  file=sys.stderr)
        if len(gi) < args.ref_min_n:
            print(f"covscan: WARNING group {g} has {len(gi)} samples (< --ref-min-n "
                  f"{args.ref_min_n}); its null rests on {int(r.sum())} reference sample(s) and "
                  f"calls in this group should be treated as provisional", file=sys.stderr)
        disp[gi] = d
        ref[gi] = r
        q, zq = classify_sample_qc(d, args.qc_max_disp, args.qc_marginal_disp, args.qc_outlier_z)
        sample_qc[gi] = q
        disp_z[gi] = zq
        nq = classify_null_quality(int(r.sum()), args.null_full_n, args.null_provisional_n)
        null_quality[gi] = nq
        n_ref_of[gi] = int(r.sum())
        print(f"covscan: group {g}: null_quality={nq} (reference={int(r.sum())}); "
              f"sample QC pass={int((q=='pass').sum())} marginal={int((q=='marginal').sum())} "
              f"noisy={int((q=='noisy').sum())}", file=sys.stderr)
        ctrl = stable_control_columns(sub, r, ctrl_all, args.control_max_disp)
        if not ctrl:
            print(f"covscan: group {g}: no control windows survived "
                  f"--control-max-disp -- skipped", file=sys.stderr)
            continue
        print(f"covscan: group {g}: n={len(gi)} reference={int(r.sum())} "
              f"control_windows={len(ctrl)}/{len(ctrl_all)}", file=sys.stderr)
        # Centre on the control baseline, then denoise, then score. Denoising first would leave the
        # control aggregate at ~0 by construction, so subtracting it again would add noise. `corr` is
        # already baseline-corrected, so everything downstream uses a zero baseline.
        base = sub[:, ctrl].mean(axis=1)
        corr = sub - base[:, None]
        # SVD is gated on the coverage class. Denoising tightens the reference spread: in evenly
        # covered groups the removed components are shared prep structure, but in sWGA-like groups they
        # include per-sample spikes, so target regions keep noise the null has lost and z inflates.
        gp = classify_coverage(float(np.nanmedian(autocorr[gi])),
                               args.swga_autocorr_hi, args.swga_autocorr_lo)
        covclass[gi] = gp
        use_svd = args.svd_k > 0 and (
            args.svd_mode == "always" or (args.svd_mode == "auto" and gp == "uniform"))
        if use_svd:
            corr = svd_denoise(corr, r, ctrl, args.svd_k)
        zero = np.zeros(len(gi))
        group_state[g] = (gi, corr, zero, r)
        ref_counts[g] = int(r.sum())
        st = subtelomeric_integrity(sub, windows, base, args.subtelo_terminal_bp)
        subtelo[gi] = st
        print(f"covscan: group {g}: median lag-1 autocorr "
              f"{np.nanmedian(autocorr[gi]):.3f} -> coverage_class {gp}"
              f"{'; SVD applied' if use_svd else ''}", file=sys.stderr)
        st_c, st_s = np.median(st[r]), mad(st[r])
        subtelo_z[gi] = (st - st_c) / st_s if st_s > 0 else 0.0

        # Pass 1: coarse genome-wide scan. Wide windows and a long minimum run favour specificity.
        # Uses the non-overlapping view when --overlap-stride is set.
        c_lr, c_win = (corr[:, flat_cols], flat_windows) if by_flat else (corr, windows)
        segs, zprof = scan(c_lr, c_win, zero, r, d, args.tiles, args.z_call, args.min_span,
                           args.max_window_gap, args.smoother)
        for si, chrom, a, b, direction, peak, n in segs:
            segments.append((int(gi[si]), chrom, a, b, direction, peak, n))

        # Discovery runs its own scan only when its settings differ from the coarse pass.
        disc_sm = args.discover_smoother or args.smoother
        if args.discover and disc_scales:
            # one scan per scale; min_span scales with the window so a wide pass is not asked for a
            # run shorter than its own window
            for sc in disc_scales:
                sp = int(round(disc_span * sc / float(disc_tiles)))
                dsegs, _ = scan(c_lr, c_win, zero, r, d, sc, args.z_call, sp,
                                args.max_window_gap, disc_sm)
                for si, chrom, a, b, direction, peak, n in dsegs:
                    disc_by_scale[sc].append((int(gi[si]), chrom, a, b, direction, peak, n))
        elif args.discover and (disc_tiles != args.tiles or disc_span != args.min_span
                                or disc_sm != args.smoother):
            dsegs, _ = scan(c_lr, c_win, zero, r, d, disc_tiles, args.z_call, disc_span,
                            args.max_window_gap, disc_sm)
            for si, chrom, a, b, direction, peak, n in dsegs:
                disc_segments.append((int(gi[si]), chrom, a, b, direction, peak, n))

        # Pass 2: fine rescan over the call regions only. Narrow windows find shorter and weaker
        # events but are less specific, so they are limited to known loci.
        if fine_cols:
            segs_f, _ = scan(corr[:, fine_cols], fine_windows, zero, r, d,
                             args.fine_tiles, args.z_call, args.fine_min_span,
                             args.max_window_gap, args.smoother)
            for si, chrom, a, b, direction, peak, n in segs_f:
                fine_segments.append((int(gi[si]), chrom, a, b, direction, peak, n))
        if args.emit_track:
            # Per-window copy ratio. cr = 2**l2r is comparable to gCNV's dCR (haploid, so 1.0 = one
            # copy). `l2r_smooth` is the same signal averaged over --fine-tiles windows, and `z_win`
            # is how far this window sits from the group's reference samples.
            tcols = track_columns(
                by, len(windows), fine_cols,
                read_bed(args.emit_track_bed) if args.emit_track_bed else None,
                args.emit_track_genome)
            if not wrote_track:
                scope = ("--emit-track-bed" if args.emit_track_bed
                         else "genome-wide" if (args.emit_track_genome or not fine_cols)
                         else "call regions +/- fine pad")
                print(f"covscan: track over {len(tcols)} windows ({scope})", file=sys.stderr)
            if tcols:
                cen = np.median(corr[np.ix_(r, tcols)], axis=0)
                spr = mad(corr[np.ix_(r, tcols)])
                spr = np.where(spr > 0, spr, np.nan)
                sm = sliding_mean(corr[:, tcols], args.fine_tiles) if len(tcols) > args.fine_tiles \
                    else None
                half = args.fine_tiles // 2
                mode_t = "wt" if not wrote_track else "at"
                with gzip.open(f"{args.out_prefix}_track.tsv.gz", mode_t) as fo:
                    if not wrote_track:
                        # covscan_qc lets a plot mark samples whose calls are not trusted. They stay
                        # in the track: the QC gate blocks calling, not viewing.
                        fo.write("sample\tcohort\tcovscan_qc\tchrom\tstart\tend\tcr\tl2r"
                                 "\tl2r_smooth\tz_win\n")
                        wrote_track = True
                    for k, c in enumerate(tcols):
                        ch, ws_, we_ = windows[c]
                        for si in range(corr.shape[0]):
                            v = corr[si, c]
                            if not np.isfinite(v):
                                continue
                            # Relative to the reference samples' level at this window, like gCNV's
                            # dCR. Against the sample's own baseline, a poorly mappable window would
                            # look deleted in every sample.
                            rel = v - cen[k]
                            zz = rel / spr[k] if np.isfinite(spr[k]) else float("nan")
                            j = k - half
                            svv = (sm[si, j] - cen[k]
                                   if sm is not None and 0 <= j < sm.shape[1] else float("nan"))
                            fo.write(f"{samples[gi[si]]}\t{g}\t{sample_qc[gi[si]]}\t"
                                     f"{ch}\t{ws_}\t{we_}\t"
                                     f"{2.0 ** rel:.4f}\t{rel:.4f}\t"
                                     f"{'' if not np.isfinite(svv) else format(svv, '.4f')}\t"
                                     f"{'' if not np.isfinite(zz) else format(zz, '.2f')}\n")
        if args.emit_windows:
            mode = "wt" if not wrote_windows else "at"
            with gzip.open(f"{args.out_prefix}_windows.tsv.gz", mode) as fo:
                if not wrote_windows:
                    fo.write("sample\tcohort\tchrom\tstart\tend\tz\n")
                    wrote_windows = True
                for chrom, (ws, we, z) in zprof.items():
                    for si in range(z.shape[0]):
                        for k in range(z.shape[1]):
                            if not np.isnan(z[si, k]):
                                fo.write(f"{samples[gi[si]]}\t{g}\t{chrom}\t{ws[k]}"
                                         f"\t{we[k]}\t{z[si, k]:.3f}\n")

    # ---- small-cohort rescue --------------------------------------------------------------
    # A small group has few references, and where a CNV is common many of them may be carriers, which
    # centres the null at carrier level. Adding the references of a similar, well-powered group helps
    # with both. It is one-directional: the donor's null never includes the recipient's samples.
    rescue_of: dict[str, tuple] = {}
    rescue_state: dict[str, tuple] = {}
    null_source = np.array(["own"] * len(samples), dtype=object)
    if args.rescue_small and len(group_state) > 1:
        for g in sorted(group_state):
            if ref_counts.get(g, 0) >= args.ref_min_n:
                continue
            pick = pick_donor(centroids, ref_counts, g,
                              args.rescue_min_similarity, args.rescue_min_donor_ref)
            if pick is None:
                # No group is similar enough. The group keeps its own null, marked so it can be told
                # apart from a large group's "own"; a poor match would create false calls.
                null_source[np.where(groups == g)[0]] = "own:no_donor"
                print(f"covscan: group {g}: no donor above r={args.rescue_min_similarity} with "
                      f">={args.rescue_min_donor_ref} references -- keeping its own null. Its "
                      f"calls stay below the admission weight; treat them as uncallable rather "
                      f"than negative.", file=sys.stderr)
                continue
            donor, sim = pick
            gi, _corr, _z0, r_g = group_state[g]
            gi_d, _corr_d, _z0d, r_d = group_state[donor]
            dref = gi_d[np.where(r_d)[0]]
            # Rebuild the pooled group from the uncorrected rows rather than stacking the two
            # corrected matrices: each was centred on its own baseline and denoised by its own
            # coverage class, so their residual scales differ.
            rows_aug = np.concatenate([gi, dref])
            sub_a = lr[rows_aug]
            r_aug = np.concatenate([r_g, np.ones(len(dref), dtype=bool)])
            ctrl_a = stable_control_columns(sub_a, r_aug, ctrl_all, args.control_max_disp)
            if not ctrl_a:
                print(f"covscan: group {g}: rescue abandoned -- no control windows survive on the "
                      f"pooled set", file=sys.stderr)
                continue
            base_a = sub_a[:, ctrl_a].mean(axis=1)
            corr_aug = sub_a - base_a[:, None]
            gp_a = classify_coverage(float(np.nanmedian(autocorr[rows_aug])),
                                     args.swga_autocorr_hi, args.swga_autocorr_lo)
            if args.svd_k > 0 and (args.svd_mode == "always"
                                   or (args.svd_mode == "auto" and gp_a == "uniform")):
                corr_aug = svd_denoise(corr_aug, r_aug, ctrl_a, args.svd_k)
            rescue_state[g] = (gi, corr_aug, np.zeros(len(r_aug)), r_aug, rows_aug)
            rescue_of[g] = (donor, sim, int(r_aug.sum()))
            null_source[gi] = f"rescued:{donor}:r={sim:.2f}"
            null_quality[gi] = "rescued"
            n_ref_of[gi] = int(r_aug.sum())
            print(f"covscan: group {g}: RESCUED -- {int(r_g.sum())} own reference(s) + "
                  f"{len(dref)} borrowed from {donor} (centroid r={sim:.2f}); null now rests on "
                  f"{int(r_aug.sum())}. Calls carry null_source={null_source[gi[0]]} and a "
                  f"null_weight capped at {args.rescue_weight_cap}.", file=sys.stderr)

    def _weight(i: int) -> float:
        """null_weight, capped when the null is not a well-powered group's own. Borrowed references
        count, but should not read as good as a native full null."""
        w = null_weight(int(n_ref_of[i]), args.null_full_n)
        return min(w, args.rescue_weight_cap) if null_source[i] != "own" else w

    with open(f"{args.out_prefix}_segments.bed", "w") as fo:
        for si, chrom, a, b, direction, peak, n in sorted(
            segments, key=lambda r: (samples[r[0]], r[1], r[2])
        ):
            fo.write(f"{chrom}\t{a}\t{b}\t{samples[si]}|{direction}|z={peak:.1f}|n={n}\t"
                     f"{min(int(abs(peak) * 100), 1000)}\t+\n")

    # ---- blocks/ tracks -------------------------------------------------------------------
    # The same segments in the shared blocks/*.bed schema (pf_cnv.blockbed), so they can be
    # intersected with the other tracks. `_blocks.bed` holds segments at the call regions,
    # `_discovery_blocks.bed` everything else. The call regions are read again here because
    # `creg_all`, built later, also contains the add-on loci.
    creg_bb = read_call_regions(args.call_regions) if args.call_regions else []
    with open(f"{args.out_prefix}_blocks.bed", "w") as fo, \
         open(f"{args.out_prefix}_discovery_blocks.bed", "w") as fd:
        for si, chrom, a, b, direction, peak, n in sorted(
            segments, key=lambda r: (samples[r[0]], r[1], r[2])
        ):
            score = min(int(abs(peak) * 100), 1000)
            on_target = bool(blockbed.loci_for(chrom, a, b, creg_bb))
            out = fo if on_target else fd
            for row in blockbed.rows(samples[si], chrom, a, b, direction, creg_bb,
                                     f"z={peak:.2f}", f"nwin={n}", score):
                out.write("\t".join(str(x) for x in row) + "\n")

    with open(f"{args.out_prefix}_samples.tsv", "w") as fo:
        fo.write("sample\tcohort\tdispersion\tdispersion_z\tis_reference\tcovscan_qc"
                 "\tn_reference\tnull_quality\tnull_weight\tnull_source"
                 "\tlag1_autocorr\tcoverage_class"
                 "\tsubtelo_integrity\tsubtelo_z"
                 "\tsubtelo_degraded\tn_dup_segments\tn_del_segments\n")
        nd = collections.Counter((s[0], s[4]) for s in segments)
        for i, s in enumerate(samples):
            # flagged, never dropped: a degraded subtelomere makes hrp-locus calls untrustworthy
            # but says nothing about the rest of the genome
            degraded = int(subtelo_z[i] <= -args.subtelo_z_degraded)
            fo.write(f"{s}\t{groups[i]}\t{disp[i]:.4f}\t{disp_z[i]:.2f}\t{int(ref[i])}\t"
                     f"{sample_qc[i]}\t{n_ref_of[i]}\t{null_quality[i]}\t"
                     f"{_weight(i)}\t{null_source[i]}\t"
                     f"{autocorr[i]:.4f}\t{covclass[i]}\t{subtelo[i]:.4f}\t"
                     f"{subtelo_z[i]:.2f}\t{degraded}\t"
                     f"{nd.get((i, 'dup'), 0)}\t{nd.get((i, 'del'), 0)}\n")

    # The format pf_cnv.delbreak --prep-manifest expects; "swga_like" matches its default
    # --swga-prep-pattern.
    with open(f"{args.out_prefix}_coverage_class.tsv", "w") as fo:
        fo.write("sample\tcoverage_class\n")
        for i, s in enumerate(samples):
            fo.write(f"{s}\t{covclass[i]}\n")

    # ---- per-locus scoring --------------------------------------------------------------
    # Keyed on call-region genes, not the footprint file's target_gene, because the two can differ
    # ("plasmepsin" against plasmepsin2 and plasmepsin3) and downstream joins on (sample, gene).
    # Footprints attach to call regions by overlap, so a tandem event spanning two genes counts for
    # both. A call region with no catalogued footprint (K13, hrp2, hrp3) still gets a row for the
    # segment line.
    idx_of = {s: i for i, s in enumerate(samples)}
    known = read_footprints(args.footprints) if args.footprints else []
    creg_all = read_call_regions(args.call_regions) if args.call_regions else []
    if args.extra_regions:
        xreg, xfp = read_extra_regions(args.extra_regions)
        # Appended here only, so add-on loci are scored but get no fine scan. Discovery also reads
        # `known`, so a candidate at an add-on locus is not reported as novel.
        creg_all = creg_all + xreg
        known = known + xfp
        print(f"covscan: +{len(xreg)} add-on locus/loci from {args.extra_regions}: "
              f"{', '.join(g for g, *_ in xreg)}", file=sys.stderr)
    if creg_all:
        wi = by_flat or window_index(windows)
        # (call-region gene) -> the catalogued footprints that fall in it
        fp_for = {}
        for gene_cr, chrom_cr, a_cr, b_cr, _gs, _ge in creg_all:
            fp_for[gene_cr] = [(fid, chrom, a, b) for fid, _tg, chrom, a, b in known
                               if chrom == chrom_cr and b > a_cr and a < b_cr]
        rows = []
        cr_of = {gene: (c, a, b) for gene, c, a, b, _gs, _ge in creg_all}
        for g, (gi, corr, zero, r) in group_state.items():
            for gene, fps_ in fp_for.items():
              if not fps_:
                  # no catalogued footprint: still emit the row so the de-novo segment line and the QC
                  # tiers reach downstream
                  c_, a_, b_ = cr_of[gene]
                  for si in gi:
                      rows.append((samples[si], g, gene, "", c_, a_, b_, 0, float("nan"),
                                   float("nan"), float("nan"), float("nan")))
                  continue
              for fid, chrom, a, b in fps_:
                z, nw, raw_sd, l2r = aggregate_z(corr, wi, zero, r, chrom, a, b,
                                    depth=sample_depth[gi] if args.depth_null else None,
                                    weights=window_depth if args.depth_weight else None,
                                    depth_bins=args.depth_bins,
                                    weight_cap=args.depth_weight_cap)
                if z is None:
                    continue
                cn = copy_number(l2r, args.ploidy)
                # A rescued group is scored against both nulls. The rescued one drives the call, and
                # z_own keeps the score from the group's own null for comparison.
                z_own = z
                if g in rescue_state:
                    _gi, corr_a, zero_a, r_a, rows_a = rescue_state[g]
                    za, _nwa, _sda, l2a = aggregate_z(
                        corr_a, wi, zero_a, r_a, chrom, a, b,
                        depth=sample_depth[rows_a] if args.depth_null else None,
                        weights=window_depth if args.depth_weight else None,
                        depth_bins=args.depth_bins, weight_cap=args.depth_weight_cap)
                    if za is not None:
                        z = za[:len(gi)]
                        cn = copy_number(l2a[:len(gi)], args.ploidy)
                for k, si in enumerate(gi):
                    rows.append((samples[si], g, gene, fid, chrom, a, b, nw, float(z[k]),
                                 raw_sd, float(cn[k]), float(z_own[k])))
        # One row per (sample, gene): the footprint select_footprint() picks for that sample. Chosen
        # per sample because one cohort can carry several distinct breakpoints at a locus.
        min_nw = getattr(args, "footprint_rank_min_windows", 6)
        fp_mode = getattr(args, "footprint_rank", "z")
        fp_margin = getattr(args, "footprint_fit_margin", 0.0)

        by_sg = {}
        for r_ in rows:
            by_sg.setdefault((r_[0], r_[2]), []).append(r_)
        best = {}
        for key, rs_ in by_sg.items():
            j = select_footprint(key[1], [x[8] for x in rs_], [x[10] for x in rs_],
                                 [x[7] for x in rs_], ploidy=args.ploidy,
                                 min_windows=min_nw, mode=fp_mode, fit_margin=fp_margin)
            best[key] = rs_[j]
        # Rows before selection, so another selection rule can be scored without repeating the scan.
        if getattr(args, "emit_footprints", False):
            with gzip.open(f"{args.out_prefix}_footprints.tsv.gz", "wt") as fo:
                fo.write("sample\tcohort\tgene\tfootprint_id\tn_windows\tz\tcn_est\n")
                for r_ in rows:
                    if not r_[3]:
                        continue
                    fo.write(f"{r_[0]}\t{r_[1]}\t{r_[2]}\t{r_[3]}\t{r_[7]}\t"
                             f"{r_[8]:.4f}\t{r_[10]:.4f}\n")
        # dup_sep per footprint = expected duplication signal / null spread (both log2), and from it
        # the threshold this locus can support. A fixed z does not transfer, because separation
        # differs between loci and cohorts.
        sep_of, zcall_of = {}, {}
        for fid in {r_[3] for r_ in rows}:
            zs_ = np.array([r_[8] for r_ in rows if r_[3] == fid], dtype=float)
            sds = [r_[9] for r_ in rows if r_[3] == fid and np.isfinite(r_[9])]
            raw = float(np.median(sds)) if sds else float("nan")
            # Per-locus dup_l2r when call_regions.onebased.tsv supplies one, else the global default.
            # It changes the threshold only where separation is marginal: with a tight null dup_sep is
            # large and z_for_locus returns z_call.
            gene_of_fp = next((r_[2] for r_ in rows if r_[3] == fid), None)
            dl2r = dup_l2r_of.get(gene_of_fp, args.dup_l2r)
            theo = dl2r / raw if raw and np.isfinite(raw) and raw > 0 else float("inf")
            # Optional empirical level: the median z of the elevated samples. Real carriers can sit
            # below the theoretical level because of subclonality, mixed infection or a footprint wider
            # than the event. With too few elevated samples the theoretical level is used.
            hi = zs_[np.isfinite(zs_) & (zs_ >= args.z_call)]
            emp = float(np.median(hi)) if len(hi) >= args.dup_level_min_n else float("nan")
            ds = emp if (args.empirical_dup_level and np.isfinite(emp)) else theo
            sep_of[fid] = ds
            zcall_of[fid] = z_for_locus(ds, args.z_call, args.min_headroom)
            # Diagnostic only: the elevated samples' median copy estimate, flagged when it disagrees
            # with --dup-l2r. It does not feed the call, because the estimate is itself attenuated.
            cns = [r_[10] for r_ in rows
                   if r_[3] == fid and np.isfinite(r_[8]) and r_[8] >= args.z_call]
            if len(cns) >= args.dup_level_min_n:
                mcn = float(np.median(cns))
                flag = "" if abs(np.log2(max(mcn, 1e-6) / args.ploidy) - args.dup_l2r) < 0.5 \
                    else f"  <-- --dup-l2r {args.dup_l2r} implies " \
                         f"{args.ploidy * 2 ** args.dup_l2r:.1f} copies"
                print(f"covscan: {fid}: {len(cns)} elevated samples, median cn_est "
                      f"{mcn:.2f}{flag}", file=sys.stderr)
        # ---- de-novo segment line -------------------------------------------------------
        # The model-free analogue of gcnv_hmm_segment: does a segment found without catalogued
        # breakpoints hit this gene? Generally weaker than the footprint aggregate, but independent of
        # the catalogue. Uses the fine pass, or the coarse pass if the fine pass gave no segments.
        seg_src = fine_segments if fine_segments else segments
        # Match on the gene, not the call window, which can be hundreds of kb around a small gene.
        seg_hit = {}
        bridges = []
        tol = args.segment_gene_tol
        group_of = {int(i): g for g, (gi, _c, _z, _r) in group_state.items() for i in gi}
        for si, chrom, s0, e0, direction, peak, nseg in seg_src:
            for gene, c_, a_, b_, gs_, ge_ in creg_all:
                if c_ != chrom:
                    continue
                # A duplication must span the whole gene; a deletion counts if it removes any part.
                # `tol` absorbs breakpoint attenuation: a window straddling a breakpoint averages event
                # with non-event sequence, so called bounds sit up to about half a window inside.
                if direction == "dup":
                    if s0 > gs_ + tol or e0 < ge_ - tol:
                        continue
                else:
                    # The deletion tolerance is directional. Near a telomere, a segment that stops just
                    # short of the gene from the interior side may continue through it, with too little
                    # scanned sequence left to show it, so it gets --segment-del-reach. A segment lying
                    # beyond the gene leaves the gene intact and gets only `tol`.
                    #
                    # The reach is gated on distance to the contig end, not on the region class: the
                    # hrp2 and hrp3 regions are themselves labelled `Core`.
                    telo_dist = min(gs_, contig_len.get(chrom, 0) - ge_)
                    interior_reach = (args.segment_del_reach
                                      if telo_dist <= args.segment_del_telomere_dist else 0)
                    # which side of the gene faces the nearer contig end (the telomere)?
                    telo_proximal = gs_ <= contig_len.get(chrom, 0) - ge_
                    if telo_proximal:
                        lo, hi = gs_ - tol, ge_ + interior_reach
                    else:
                        lo, hi = gs_ - interior_reach, ge_ + tol
                    if e0 <= lo or s0 >= hi:
                        continue
                    # A segment that does not overlap the gene itself needs evidence that the deletion
                    # continues into it; intact sequence there would show that it stopped.
                    if e0 <= gs_ or s0 >= ge_:
                        # Primary test: are the gene's own windows at deletion-level depth? Needs no
                        # null and is not diluted by intact flanks. See gene_depleted_windows.
                        if args.segment_del_min_windows > 0:
                            gcols = [j for (ws_, we_, j) in by.get(chrom, [])
                                     if we_ > gs_ and ws_ < ge_]
                            n_dep, _mn = gene_depleted_windows(lr[si], gcols,
                                                               args.segment_del_depth_frac)
                            if n_dep < args.segment_del_min_windows:
                                continue
                        else:
                            # fallback: z over the segment end through the gene (--segment-del-gap-z)
                            br = (e0, ge_) if e0 <= gs_ else (gs_, s0)
                            bridges.append((si, gene, chrom, br[0], br[1],
                                            direction, peak, s0, e0))
                            continue
                key = (samples[si], gene)
                prev = seg_hit.get(key)
                if prev is None or abs(peak) > abs(prev[1]):
                    seg_hit[key] = (direction, peak, s0, e0)

        # Fallback test: admit a short-stopping deletion only if the sequence from the segment through
        # the gene is depleted. Batched by interval, since segment bounds land on window edges.
        n_admit = 0
        by_iv = collections.defaultdict(list)
        for si, gene, chrom, ba, bb, direction, peak, s0, e0 in bridges:
            by_iv[(chrom, ba, bb)].append((si, gene, direction, peak, s0, e0))
        for (chrom, ba, bb), members in by_iv.items():
            zc = {}
            for g, (gi, corr, zero, r) in group_state.items():
                z, nw, _sd, _l2 = aggregate_z(corr, wi, zero, r, chrom, ba, bb)
                if z is not None:
                    zc[g] = (gi, z)
            for si, gene, direction, peak, s0, e0 in members:
                g = group_of.get(int(si))
                if g not in zc:
                    continue
                gi, z = zc[g]
                pos = int(np.where(gi == si)[0][0])
                if not (np.isfinite(z[pos]) and z[pos] <= -args.segment_del_gap_z):
                    continue
                n_admit += 1
                key = (samples[si], gene)
                prev = seg_hit.get(key)
                if prev is None or abs(peak) > abs(prev[1]):
                    seg_hit[key] = (direction, peak, s0, e0)
        if bridges:
            print(f"covscan: {n_admit}/{len(bridges)} short-stopping deletion segments admitted "
                  f"(runway depleted at z <= -{args.segment_del_gap_z})", file=sys.stderr)
        with open(f"{args.out_prefix}_loci.tsv", "w") as fo:
            fo.write("sample\tcohort\tgene\tfootprint_id\tchrom\tstart\tend\tn_windows"
                     "\tz\tcn_est\tdup_sep\tz_used\tcall"
                     "\tsegment_call\tsegment_z\tsegment_start\tsegment_end"
                     "\tcovscan_qc\tnull_quality\tnull_weight\tn_reference"
                     "\tnull_source\tz_own\tcoverage_class\n")
            for (s, gene), r_ in sorted(best.items()):
                fid = r_[3]
                # footprints and call regions come from 1-based assets
                fp_start, fp_end = interval0(r_[5], r_[6])
                zc = zcall_of.get(fid, args.z_call)
                z = r_[8]
                si_ = idx_of[s]
                sh = seg_hit.get((s, gene))
                sc = sh[0] if sh else "none"
                sz = f"{sh[1]:.2f}" if sh else ""
                ss = str(sh[2]) if sh else ""
                se = str(sh[3]) if sh else ""
                zo = r_[11]
                # coverage_class repeats the label in _coverage_class.tsv, so integrate needs only
                # this file
                qcols = (f"{sample_qc[si_]}\t{null_quality[si_]}\t{_weight(si_)}\t"
                         f"{n_ref_of[si_]}\t{null_source[si_]}\t"
                         f"{'' if not np.isfinite(zo) else format(zo, '.2f')}\t{covclass[si_]}")
                if not np.isfinite(z):
                    # No catalogued footprint (K13, hrp2, hrp3): `no_footprint`, which is not the same
                    # as `no_call`. The segment line and the QC tiers still apply.
                    fo.write(f"{s}\t{r_[1]}\t{gene}\t\t{r_[4]}\t{fp_start}\t{fp_end}\t0"
                             f"\t\t\t\t\tno_footprint\t{sc}\t{sz}\t{ss}\t{se}\t{qcols}\n")
                    continue
                # Two-sided: a confident call must also come within --z-below-dup of the expected event
                # level, and a confident negative must sit further below it. Anything else is ambiguous.
                z_dup = z - sep_of.get(fid, args.z_call)
                if z >= zc and z_dup > -args.z_below_dup:
                    call = "dup"
                elif z <= -zc and (-z) - sep_of.get(fid, args.z_call) > -args.z_below_dup:
                    call = "del"
                elif abs(z) < zc and (abs(z) - sep_of.get(fid, args.z_call)) <= -args.z_below_dup:
                    call = "no_call"
                else:
                    call = "ambiguous"
                fo.write(f"{s}\t{r_[1]}\t{gene}\t{fid}\t{r_[4]}\t{fp_start}\t{fp_end}\t"
                         f"{r_[7]}\t{z:.2f}\t{r_[10]:.2f}\t"
                         f"{sep_of.get(fid, float('nan')):.2f}\t{zc:.2f}\t{call}\t"
                         f"{sc}\t{sz}\t{ss}\t{se}\t{qcols}\n")

    # ---- unsupervised discovery ------------------------------------------------------------
    if args.discover:
        wi = by_flat or window_index(windows)
        # per-sample z over an arbitrary interval, pooled across groups -- used both to score a
        # candidate and (in merge_scales) to score the annulus between two nested candidates.
        def _z_over(chrom, a, b):
            zz = np.full(len(samples), np.nan)
            for g, (gi_, corr_, zero_, r_) in group_state.items():
                z_, _nw, _sd, _l2 = aggregate_z(corr_, wi, zero_, r_, chrom, a, b)
                if z_ is not None:
                    zz[gi_] = z_
            return zz
        idx_by_name = {s: i for i, s in enumerate(samples)}
        samp_group = {samples[i]: g for g, (gi_, *_r) in group_state.items() for i in gi_}
        paralogs = read_bed(args.paralog_bed) if args.paralog_bed else {}
        blacklist = (read_bed_named(args.artifact_blacklist)
                     if args.artifact_blacklist else {})
        carrier_detail: dict[tuple, list] = {}

        def annulus_z(chrom, wa, wb, na, nb, carrier_names):
            """Median z of the narrow candidate's carriers over the sequence the wide candidate
            adds."""
            ivs = [(wa, na), (nb, wb)]
            ivs = [(x, y) for x, y in ivs if y - x >= args.discover_bin]
            if not ivs or not carrier_names:
                return None
            ci = [idx_by_name[s] for s in carrier_names if s in idx_by_name]
            if not ci:
                return None
            vals = []
            for x, y in ivs:
                zz = _z_over(chrom, x, y)[ci]
                zz = zz[np.isfinite(zz)]
                if zz.size:
                    vals.append(float(np.median(zz)))
            return float(np.median(vals)) if vals else None

        scale_srcs = ([(sc, disc_by_scale[sc]) for sc in disc_scales] if disc_scales
                      else [(disc_tiles, disc_segments if disc_segments else segments)])
        disc = []
        for scale, src in scale_srcs:
          for direction in ("dup", "del"):
            for chrom, a, b, peak, ncl in discover_footprints(
                src, len(samples), direction=direction,
                bin_bp=args.discover_bin, min_frac=args.discover_min_frac,
                bounds_tol=args.discover_bounds_tol
            ):
                zs = np.full(len(samples), np.nan)
                l2s = np.full(len(samples), np.nan)
                nw = 0
                for g, (gi, corr, zero, r) in group_state.items():
                    z, nw, _sd, l2 = aggregate_z(corr, wi, zero, r, chrom, a, b,
                                        depth=sample_depth[gi] if args.depth_null else None,
                                        weights=window_depth if args.depth_weight else None,
                                        depth_bins=args.depth_bins,
                                        weight_cap=args.depth_weight_cap)
                    if z is not None:
                        zs[gi] = z
                        if l2 is not None:
                            l2s[gi] = l2
                ok = ~np.isnan(zs)
                if not ok.any():
                    continue
                signed = zs if direction == "dup" else -zs
                sep, ncar = separation_score(signed[ok], args.z_call)
                cls, fid, gene = classify_novelty(chrom, a, b, known, args.novel_tol)
                gbody = ";".join(genes_overlapped(chrom, a, b, creg_all))
                fp_id, fp_gene, fp_frac = footprint_capture(chrom, a, b, known)
                frac = ncar / max(int(ok.sum()), 1)
                # list which samples carry it, so a candidate can be followed up
                cidx = np.where(ok & (signed >= args.z_call))[0]
                carriers = ";".join(samples[i] for i in cidx)
                mem = [s for s in src
                       if s[1] == chrom and s[4] == direction and s[3] > a and s[2] < b]
                conc, smad, emad = bound_concordance(mem, a, b)
                if args.discover_min_concordance and np.isfinite(conc) \
                        and conc < args.discover_min_concordance:
                    continue
                # Per-carrier strength in long format, so the carrier list can be cut on z without
                # re-running the scan. Discovery's own thresholds only decide which loci are found.
                det = [(samples[i], samp_group.get(samples[i], ""),
                        float(signed[i]), float(l2s[i]))
                       for i in cidx]
                czs = [d_[2] for d_ in det]
                crs = [2.0 ** d_[3] for d_ in det if np.isfinite(d_[3])]
                npar = sum(1 for s_, e_ in paralogs.get(chrom, []) if e_ > a and s_ < b)
                # Overlap with a known reference-mapping artifact. n_paralog_genes is only a hint,
                # since a real event can sit beside a paralog.
                bl = ";".join(sorted({
                    nm for s_, e_, nm in blacklist.get(chrom, []) if e_ > a and s_ < b}))
                row = (chrom, a, b, direction, peak, ncl, ncar, round(frac, 4),
                       sep, round(conc, 3), int(smad) if np.isfinite(smad) else "",
                       int(emad) if np.isfinite(emad) else "", cls, gbody,
                       fp_id, fp_gene, round(fp_frac, 3), nw, carriers, scale,
                       round(float(np.median(czs)), 2) if czs else "",
                       round(float(np.median(crs)), 3) if crs else "",
                       npar, bl)
                carrier_detail[row] = det
                disc.append(row)
        # Rank by separation, then by lower carrier fraction: a candidate carried by much of the cohort
        # is more likely an artifact. It ranks rather than filters, because a real polymorphism can be
        # common too.
        if disc_scales and len(disc_scales) > 1:
            n_before = len(disc)
            packed = [dict(chrom=r_[0], a=r_[1], b=r_[2], dir=r_[3], sep=r_[8],
                           carriers=tuple(r_[18].split(";")) if r_[18] else (), row=r_)
                      for r_ in disc]
            disc = [p_["row"] for p_ in merge_scales(packed, annulus_z,
                                                     args.discover_annulus_frac)]
            print(f"covscan: multi-scale discovery {disc_scales} -- {n_before} candidates across "
                  f"scales merged to {len(disc)} by the annulus rule", file=sys.stderr)
        disc.sort(key=lambda r_: (-r_[8], r_[7]))
        if args.discover_dedupe_frac:
            n_before = len(disc)
            disc = dedupe_candidates(disc, lambda c: c[0], lambda c: c[1], lambda c: c[2],
                                     lambda c: c[3], args.discover_dedupe_frac)
            if n_before != len(disc):
                print(f"covscan: discovery collapsed {n_before - len(disc)} re-discovered "
                      f"candidate(s) overlapping a higher-ranked one", file=sys.stderr)
        # Blacklisted candidates are dropped, with the reason logged, unless --keep-blacklisted is set.
        if blacklist and not args.keep_blacklisted:
            # The blacklist reason is the last field of the row. The field before it, n_paralog_genes,
            # is a hint and must not be used as a filter.
            dropped = [d_ for d_ in disc if d_[-1]]
            if dropped:
                disc = [d_ for d_ in disc if not d_[-1]]
                for d_ in dropped:
                    print(f"covscan: discovery dropped {d_[0]}:{d_[1]}-{d_[2]} {d_[3]} "
                          f"(carrier fraction {d_[7]}) -- artifact blacklist: {d_[-1]}",
                          file=sys.stderr)
                print(f"covscan: {len(dropped)} blacklisted candidate(s) dropped from discovery; "
                      f"--keep-blacklisted retains them with the reason in artifact_blacklist",
                      file=sys.stderr)

        with open(f"{args.out_prefix}_discovered.tsv", "w") as fo:
            fo.write("chrom\tstart\tend\tdirection\tpeak_recurrence\tn_in_cluster"
                     "\tn_carriers\tcarrier_fraction\tseparation\tbound_concordance"
                     # gene_body = genes the candidate overlaps. footprint_* = the catalogued span it
                     # captures, which can sit tens of kb from its own gene.
                     "\tstart_mad\tend_mad\tnovelty\tgene_body"
                     "\tfootprint_id\tfootprint_gene\tfootprint_captured\tn_windows"
                     "\tcarriers\tscale_tiles\tcarrier_z_median\tcarrier_cr_median"
                     "\tn_paralog_genes\tartifact_blacklist\n")
            for d in disc:
                fo.write("\t".join(f"{x:.2f}" if isinstance(x, float) else str(x)
                                    for x in d) + "\n")
        # One row per (candidate, carrier). candidate_id is chrom:start-end:direction of the candidate.
        with open(f"{args.out_prefix}_discovered_carriers.tsv", "w") as fo:
            fo.write("candidate_id\tchrom\tstart\tend\tdirection\tgene_body\tnovelty"
                     "\tsample\tcohort\tcarrier_z\tcarrier_cr\tcarrier_l2r\n")
            for d in disc:
                cid = f"{d[0]}:{d[1]}-{d[2]}:{d[3]}"
                for s_, g_, z_, l2_ in sorted(carrier_detail.get(d, ()),
                                              key=lambda x: -x[2]):
                    cr_ = f"{2.0 ** l2_:.3f}" if np.isfinite(l2_) else ""
                    l2t = f"{l2_:.4f}" if np.isfinite(l2_) else ""
                    fo.write(f"{cid}\t{d[0]}\t{d[1]}\t{d[2]}\t{d[3]}\t{d[13]}\t{d[12]}"
                             f"\t{s_}\t{g_}\t{z_:.2f}\t{cr_}\t{l2t}\n")
        nn = sum(1 for d in disc if d[12] != "known")
        print(f"covscan: {len(disc)} recurrent footprints discovered "
              f"({nn} not matching a catalogued span)", file=sys.stderr)

    print(f"covscan: {len(segments)} segments over "
          f"{len({s[0] for s in segments})} samples", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
