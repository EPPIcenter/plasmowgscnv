"""Sliding-window coverage CNV scan -- a cheap, model-free evidence line.

Where gCNV fits a cohort read-depth model, this just asks: over a run of small fixed
windows, is a sample's coverage displaced from the cohort's well-behaved samples? On
IMMERSE Uganda that recovers the CRT duplication breakpoints to +/-2 kb (z>=4 spanning
400,600-443,100 against a truth of 398,898-441,000) in ~0.1 s per contig, which makes
it usable as a genome-wide scan rather than only a targeted test.

Method (mirrors the MicrohaplotypeCNV coverage axis):
  1. mosdepth mean depth over fixed windows -> per-sample median-normalise -> log2.
  2. Per-sample QC: MAD across windows. Noisy samples (sWGA over-amplification) inflate
     the null for every window at once, so they are excluded from the REFERENCE set --
     they are still called, they just do not define the null.
  3. Reference-null: control-region windows pruned to those that are stable IN THIS
     COHORT, then averaged per sample to give a normalising baseline.
  4. Sliding mean of the control-subtracted log2 over `tiles` windows, then z against
     the reference median/MAD per window position.
  5. Call runs of >= `min_run` consecutive windows past +/-`z_call`.

Why runs and not windows: at a single locus of ~10-20 windows the one-vs-two-copy
separation is only ~2-5 null SDs, so a bare |z|>=4 cut fires on tail noise (35 samples
at K13, 37 at GCH1). A real segmental event is coherent across consecutive windows;
noise is not. The run-length requirement, not the threshold, is what buys specificity.

The reference set is derived from the coverage alone -- no gCNV, no CNV-negative sample
list. At 13% CRT-duplication prevalence carriers do not move a median or a MAD, so
excluding noisy samples matters far more than excluding carriers (sens 88% vs 60%).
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
    """BED -> {chrom: [(start, end, name), ...]}, keeping column 4 as the reason.

    The name matters here: an artifact blacklist entry has to say WHY it is blacklisted, so a
    dropped candidate can be argued with rather than just disappearing.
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

    Deliberately the SAME quantity cluster.centroids() writes to cluster_centroids.tsv -- median
    over all members, over all windows -- recomputed here so the donor search does not depend on
    that file being present. Two narrower definitions were tried and both attenuate the signal:
    restricting to the reference rows makes the median noisy in exactly the small groups this is
    for, and restricting to the CONTROL windows drops the high-variance windows where prep bias is
    most visible. Together they read r=0.54 for a pair the clustering scores at 0.78, which is
    enough to push a genuinely similar donor below the floor.

    Carriers in the profile are not a concern: a 30 kb event is a rounding error across 40k windows.
    """
    return np.nanmedian(sub, axis=0)


def pick_donor(centroids, ref_counts, recipient, min_similarity, min_donor_ref):
    """Best donor group for `recipient`, or None.

    A donor must be well powered in its OWN right (`min_donor_ref`) and its bias profile must
    actually resemble the recipient's. The similarity floor is not optional: a deliberately wrong
    donor (centroid r < 0) inflated every z in the recipient -- its NEGATIVES landed at z 9.9,
    which would call the whole group -- while its threshold-free AUC looked *better* than the good
    donor's. AUC is the wrong lens because calling happens at a fixed z; borrowing from an
    unrelated group destroys the calibration, not the ranking. Never pick a donor by size alone.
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

    The default is the FINE columns -- the call regions plus their pad -- because the plot a
    reviewer wants is of a locus, and genome-wide is n_samples x n_windows rows (77M at 1,872
    samples / 500 bp). An explicit BED names other regions; `genome` takes everything, as does a
    run with no call regions to scope to.
    """
    if bed is not None:
        return sorted(overlapping_columns(by_chrom, bed))
    if genome or not fine_cols:
        return list(range(n_windows))
    return sorted(fine_cols)


def classify_sample_qc(disp, max_disp: float, marginal_disp: float, outlier_z: float):
    """Per-sample noise tier within ONE group: pass / marginal / noisy.

    Mirrors genotype.py's coverage_qc, but computed from covscan's own dispersion so it needs no
    gCNV. It earns its place: on IMMERSE Uganda the covscan false positives at CRT were 79%
    hyperamplified against a 32% baseline, and excluding the noisiest ~30% took PPV from 57% to
    76% while RAISING recall among the samples kept (86% -> 91%) -- the excluded positives were
    ones that could not be called anyway.

    Do NOT read that as gating rescuing discovery. Re-measured 2026-08-30, gating is what lets CRT
    appear in the Uganda candidate list AT ALL -- but only at fine scan resolution, and it lands
    rank 21 of 21 (sep 4.96, 15 carriers). At the coarse resolution discovery actually runs at, CRT
    never clears the recurrence floor under any gate: its ~42 kb footprint yields 8-16 segments
    against the 12-18 that 5% of the cohort requires. Discovery finds high-amplitude prevalent
    events (MDR1, GCH1, plasmepsin all rank top-12 of 66 on the control cohort); an attenuated
    ~1.25-copy event inside a repeat is at the edge of what it can see.

    ABSOLUTE threshold first, outlier rule second. A purely relative rule would call most of a
    uniformly-noisy cohort "pass" (Uganda's median dispersion is itself high) and would exclude a
    third of a clean cohort for no reason. The outlier arm then catches a sample far worse than its
    own group even when it sits under the absolute bar.

    The 0.35/0.45 defaults sit at the knee on both cohorts measured and there is no free recall to
    win by moving them: on Uganda PPV stays at 100% out to 0.38 and buys exactly one more true
    positive, which the 1,872-sample control cohort pays for with one more plasmepsin FP. The
    lever worth pulling is instead WHICH TIERS get to speak downstream -- pass-only is 15 TP/0 FP
    on Uganda where pass+marginal is 21 TP/2 FP -- which is integrate's decision, not this
    function's.

    Against gCNV's dCR-based coverage_qc the agreement is substantial but not redundant (87.7%,
    Cohen's kappa 0.753 on Uganda); the 10 samples covscan calls noisy and gCNV calls pass sit at
    2.5x the cohort median dispersion, so the disagreement is not obviously in gCNV's favour.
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
    """How much of a full null this group actually has, as a 0-1 weight.

    The tiers are a step function on the same quantity, and the step is in the wrong place: a
    group that falls back to the `--ref-min-n` floor (50) can never reach `--null-full-n` (100),
    so EVERY sWGA group is permanently `provisional` however large it is -- their dispersion
    exceeds --ref-max-disp by construction, so they always fall back. On the global 602 cohort
    that put 219 samples holding 24 of 53 CRT positives permanently out of scope, and the two
    groups concerned sat at 83 and 90 references: not 100, but not 50 either.

    A weight says that. Downstream can pick a cut, or scale confidence continuously, instead of
    inheriting a bar that a whole library-prep class cannot clear.
    """
    return round(min(1.0, n_ref / float(full)) if full > 0 else 0.0, 3)


def classify_null_quality(n_ref: int, full: int, provisional: int) -> str:
    """How much the group's null can be trusted: full / provisional / unusable.

    From the subsample sweep on the global cohort, holding everything else fixed and varying only
    cohort size: at 6 reference samples FP was 0.55 and every sample got a K13 call; at 22, 0.145;
    at 62, 0.093; at 255+, 0.036. Recall barely moved (0.77-1.00) above n=50, so what a bigger
    reference buys is specificity. Below ~25 the method is not degraded, it is meaningless.
    """
    if n_ref >= full:
        return "full"
    if n_ref >= provisional:
        return "provisional"
    return "unusable"


def sample_dispersion(lr: np.ndarray, cols=None) -> np.ndarray:
    """Per-sample spread about the CENTROID OF ITS OWN GROUP, over control windows.

    Measured against the whole cohort this statistic reports library prep, not noise:
    on the 5-prep global cohort prep membership explained 45% of its variance (53% when
    restricted to control windows), which made the clean global cohort score noisier
    (0.503) than the noisy sWGA one (0.357). Computed within a prep group instead, prep
    explains 1-2%, the ordering inverts to the correct one (global 0.249 vs Uganda 0.335),
    and agreement with gCNV median dCR rises from 0.68 to 0.77.

    Callers must therefore pass one group at a time.
    """
    x = lr if cols is None else lr[:, cols]
    return np.median(np.abs(x - np.median(x, axis=0)), axis=1)


def reference_samples(disp: np.ndarray, max_disp: float, min_frac: float, min_n: int,
                      neutral: "np.ndarray | None" = None, neutral_floor: int = 10):
    """Boolean mask of samples clean enough to define the null, within one group.

    Absolute threshold first so the same setting means the same thing across cohorts;
    if that leaves too few (a uniformly noisy group), fall back to the cleanest
    `min_frac`, floored at `min_n`.

    `neutral` (optional) is a mask of samples KNOWN not to carry a CNV at the loci being scored.
    Selection is otherwise on DISPERSION ALONE -- how clean a library is, not whether it carries an
    event -- so nothing keeps carriers out of the null. That is not hypothetical: a 29-sample group
    where 21 carried the same duplication built 70% of its "reference" set from carriers. Where the
    caller can say which samples are neutral, intersecting is strictly better.

    It is a PREFERENCE, not a filter -- but the fallback has a FLOOR. Requiring the neutral
    intersection to supply the full `want` was wrong, and the 2204-sample run shows why: hrp3
    carriers self-segregated into a 94-sample cluster that was 78% carriers with only 17 neutrals.
    17 < want (ref_min_n 50), so selection fell back to dispersion alone, took 89 of 94 samples --
    carriers included, since carriers are not noisy -- and the carriers' own chr11 duplication
    BECAME the baseline: their z median was 0.21 against 8.8 under a cleaner clustering, and only 19
    of 104 Pattern-1 carriers reached z>=4.

    The counterfactual is in the same run: cohort19 was equally carrier-dominated (76%) but its
    reference set was only 5 samples, effectively its neutrals, and its carriers scored z median
    6.53. A SMALL CLEAN null beats a large contaminated one.

    So neutrals are used whenever they can supply `neutral_floor` (default 10), even when that is
    fewer than `want`; only below the floor does it fall back to dispersion. The floor still guards
    the original failure -- a 24-sample sWGA set whose over-inclusive reference drove all three known
    CRT positives to z=0.00 -- because a handful of samples is a worse null than a noisy one.
    """
    n = len(disp)
    ref = disp <= max_disp
    # Fallback size when the absolute threshold admits too few. `min_n` is a floor only where the
    # cohort can actually supply it -- taking min(min_n, n) instead made `want` == n on any cohort
    # smaller than min_n, so the fallback selected EVERY sample and the null was built from the
    # whole cohort, carriers and noisiest libraries included. On a 24-sample sWGA set that put all
    # 24 in the reference set and nothing could deviate from it -- all three known CRT positives
    # scored z=0.00. Below min_n the fraction governs and the caller is warned.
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
    """Keep control windows that are actually well behaved in THIS cohort."""
    if not cols:
        return []
    d = mad(lr[ref][:, cols])
    return [c for c, v in zip(cols, d) if v <= max_disp]


def subtelomeric_integrity(lr, windows, base, terminal_bp: int = 70000) -> np.ndarray:
    """Per-sample median log2 coverage over the terminal `terminal_bp` of core on each contig.

    Separates a real subtelomeric deletion from a sample that has simply lost coverage at every
    chromosome end. On the 602-sample global cohort, 14 samples called as hrp3 deletions sat at
    -1.48 here against -0.31 for intact samples, while the two with a genuine 13-11++ (confirmed
    by chr11 duplication) sat at -0.24 -- i.e. normal. Validated on lab strains: PfHB3, HB3-02,
    HB3-UCSF and PfSD01 are all true hrp3 deletions and all score normally (-0.01 to -0.38).

    The median ACROSS contigs is the point: a real event touches one or two chromosome ends, a
    degraded library touches all of them, so the median moves only for the latter. Prep shifts it
    (sWGA -0.49 vs WGS -0.26 on matched pairs), so judge it per group, not against a fixed cut.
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
    """Per-sample lag-1 autocorrelation of the log2 coverage profile -- an sWGA detector.

    Selective WGA primes at fixed motifs, so its coverage rises and falls in waves spanning many
    windows and adjacent windows track each other; ordinary WGS coverage is closer to independent
    between windows. On 7 matched pairs (same DNA, both preps) the separation is complete: sWGA
    0.883-0.916 against 0.563-0.725 for the very same samples prepped as WGS.

    It is a SHAPE statistic, so depth does not drive it: correlation with median depth across 94
    samples is +0.069, and the extremes run the wrong way for a confound (82x sWGA libraries score
    0.88-0.90 while 607-950x WGS libraries score 0.64-0.69).

    Cross-checked against cohorts of known composition: IMMERSE Uganda (all sWGA) has every cluster
    above 0.85; the global set (mixed) splits 3 clusters at 0.85-0.92 from 2 at 0.58-0.72.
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
    """swga_like / uniform / unknown for ONE group.

    Deliberately named for the PHENOTYPE, not the protocol. What is measured is how uniform the
    coverage is; sWGA is the usual cause of a non-uniform profile but hybrid capture, a degraded
    library or heavy duplication can look the same. Everything downstream keys on the phenotype
    anyway -- uneven coverage is what swamps Delly's intra-chromosomal calls and flattens the
    chr11 duplication ratio, whatever produced it.

    Classified per GROUP rather than per sample: prep is a property of the batch, a group median is
    robust to individual outliers, and the cohorting already exists. The band between `lo` and `hi`
    is deliberate -- the observed gap runs 0.721 to 0.846, and a group landing inside it should be
    reported as unknown rather than forced to a side.
    """
    if np.isnan(median_autocorr):
        return "unknown"
    if median_autocorr >= hi:
        return "swga_like"
    if median_autocorr <= lo:
        return "uniform"
    return "unknown"


def svd_denoise(lr, ref, fit_cols, k: int):
    """Remove the top-k shared sample-level components. Ported from MicrohaplotypeCNV::svd_denoise.

    The components are fitted on CONTROL columns only and then projected out of every column, so a
    recurrent CNV can never define a component and then be subtracted as one. That distinction is
    the whole game: gCNV's learnable bias factors are fitted on all intervals, and at n=374 they
    absorbed the recurrent CRT amplicon and erased it -- the failure this session spent a long time
    diagnosing. Fitting on controls is structurally immune to that.

    Computed from the Gram matrix (samples x samples) rather than a full SVD of samples x 41k
    windows: with samples << windows the left singular vectors are the eigenvectors of X Xt, which
    is a few hundred squared and effectively free. Keeps covscan's speed advantage over gCNV.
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

    GC bias is a per-SAMPLE property of the library chemistry -- P. falciparum's ~19% GC genome
    makes it unusually exposed, and two samples in one prep group can carry different trends. That
    is why this runs before the group baseline rather than being left to it: subtracting a shared
    reference profile cannot remove a trend that differs between the samples sharing it, and
    subtracting a per-sample trend afterwards would fight the SVD components.

    Binned-median rather than a loess fit: same shape with no smoothing parameter to tune, and it
    reuses the quantile-binning already used for the depth-stratified null. Bins are quantiles of
    GC so each holds a comparable number of windows (a fixed GC grid would put almost every Pf
    window in two bins). The correction is recentred to leave the sample's overall level alone --
    only the SHAPE against GC is removed, never the depth.

    `fit_cols` restricts the per-bin medians to control (copy-neutral) windows while still APPLYING
    the correction genome-wide, for the same reason svd_denoise fits on controls: a real
    amplification whose windows fall in one GC bin contributes to that bin's median and gets
    partly subtracted along with the bias. Fitting on all windows cost 2 points of MDR1 recall at
    the tiered operating point (and 10 unfiltered) against fitting on controls -- the correction
    was eating the signal it was meant to clean up around.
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
    """Sort key choosing WHICH catalogued footprint becomes a sample's reported/called row.

    This is a CALLING decision, not a reporting one: the winning row's `call` is what integrate
    reads. It only bites where a locus catalogues several spans -- MDR1 has 28, GCH1 10, CRT 7,
    plasmepsin 3.

    Direction always dominates. A footprint pointing the wrong way (a depletion at a duplication
    locus) is evidence AGAINST the call, never the best evidence for it, so it wins only when
    nothing points the right way -- and then the row visibly shows covscan disagreeing.

    `mode="z"` (the default, and what every published run used) breaks ties on |z|.
    `mode="fit"` breaks them on the copy-estimate deviation from `ploidy`, with |z| behind it.

    WHICH IS RIGHT DEPENDS ON CARRIER PREVALENCE, which is why neither is hard-coded and the
    default stays where the published results are. Measured 2026-09-08:

    * z is LENGTH-CONFOUNDED. Aggregate z grows with the window count, so among spans that all
      contain the real amplicon the WIDEST wins, and a span wider than the sample's own event
      averages amplified with flat sequence -- so the winner carries the most DILUTED cn_est and
      the copy test can file a true carrier as `ambiguous`. Null-free fold per span on cohort7
      MDR1 carriers: gene body 3.23x, dup_3 (14.7 kb) 1.40x, dup_19 (35.8 kb) 1.34x, dup_8
      (199 kb) 1.07x.
    * At HIGH prevalence that dilution dominates and fit wins by a lot. Within one cluster at 75%
      carrier prevalence with a neutral list, confident recall went 0.066 -> 0.775 (MDR1),
      0.274 -> 0.844 (plasmepsin), 0.244 -> 0.671 (GCH1), at no precision cost.
    * At the LOW prevalence of a real cohort, fit LOSES. Re-scored on run A (2,185 samples,
      carriers 7.1-13.3%) against Pf8: MDR1 precision 1.000 -> 0.802, plasmepsin 1.000 -> 0.574,
      GCH1 0.903 -> 0.713. Only GCH1 gained recall (0.493 -> 0.614).

    The mechanism behind that loss is MULTIPLICITY, not weak evidence: picking the best-fitting of
    28 spans is a maximum statistic, so for a true negative it cherry-picks the most favourable
    span. Gating fit behind `z_call` was tried and changed NOTHING (the winners already clear it),
    which rules out low-significance spans as the cause. A fit rule therefore needs a multiplicity
    correction -- penalise by the number of candidates, or require the winner to beat the runner-up
    -- before it can be a safe default. `z_call` is kept in the signature for that work.

    `min_windows` stops a 2-window span winning on a cn_est posted from noise.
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
    """Index of the footprint that becomes this sample's row at this locus.

    MULTIPLICITY IS THE REASON THIS IS NOT JUST argmax(fit). Picking the best-fitting of 28
    catalogued MDR1 spans is a MAXIMUM statistic: for a true negative it cherry-picks whichever
    span happens to look most amplified. Measured on run A (2,185 samples, carriers 7.1-13.3%),
    pure fit took confident precision from 1.000 to 0.802 at MDR1 and 1.000 to 0.574 at
    plasmepsin. Gating fit behind `z_call` did not help at all -- the winners already clear it --
    so the problem is not weak evidence, it is choosing a maximum over many candidates.

    `fit_margin` is the correction: the best-fitting span must beat the RUNNER-UP by that many
    copies before its verdict is taken. A real amplicon whose boundaries actually match one
    catalogued span beats the next-best span by a clear margin; a negative sample's noise-driven
    maximum does not, because several spans then look equally unremarkable. When the margin is not
    met the selection falls back to the historic |z| winner, which is biased toward wide, diluted
    spans and is therefore the conservative choice.

    mode="z" reproduces every published run and ignores `fit_margin` entirely.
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

    Reported because the alternative is assuming one. `dup_sep` was originally derived from a
    hardcoded 1->2 copy change (`--dup-l2r 1.0`), which is 5x wrong on MDR1 amplifications that
    actually sit near 3 copies -- the threshold it produced was calibrated for an event size the
    data does not have. A per-sample estimate makes the assumption visible instead of buried.

    It is an AGGREGATE over the whole footprint and assumes a clonal, haploid genome, so a mixed
    infection, a subclonal amplification, or an event covering only part of the footprint all read
    out as a fractional copy number -- 1.4 copies means "elevated", not "1.4 genomes".
    """
    with np.errstate(over="ignore"):
        cn = ploidy * np.power(2.0, np.asarray(l2r, dtype=float))
    return np.clip(cn, 0.0, cn_max)


def depth_null(values, depth, ref_mask, n_bin: int = 15, min_bin: int = 20):
    """Depth-stratified null: interpolate centre and spread across log10-depth bins.

    Ported from MicrohaplotypeCNV::depth_null. One null for a whole group is simultaneously too
    strict for deep samples and too lenient for shallow ones, because the spread of a coverage
    ratio narrows as depth rises. IMMERSE Uganda spans 57-464x and the global set 89-161x per
    group, so a single centre/spread is being asked to describe both ends of a 8x depth range.

    Falls back to a FLAT null when there are too few reference samples to say how the width varies
    with depth -- the honest answer rather than a fitted curve through noise. Bins are quantiles of
    log10 depth, each needing `min_bin` samples, and the result is linearly interpolated with
    constant extrapolation beyond the outermost bin centres.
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
    """Threshold for one locus, in null-SD units. Ported from MicrohaplotypeCNV::z_for_locus.

    A true duplication sits `dup_sep` null-SDs above the null, so `z_call < dup_sep` is a hard
    coherence constraint -- a threshold above the two-copy level cannot be met by a real event.
    Use the default where there is headroom to spare, otherwise fall back to the midpoint
    `dup_sep/2`, the maximum-likelihood boundary at that locus under equal priors.

    This is what we reached for independently when a fixed z=6 gave PPV 93% on the clean global
    cohort but only 67% on noisy Uganda: the threshold has to follow the separation the locus
    actually has, not be set once for every cohort.
    """
    return z_call if z_call <= dup_sep - min_headroom else dup_sep / 2.0


def call_two_sided(z, z_dup, z_call: float, z_below_dup: float = 2.0):
    """dup / no_dup / ambiguous. Ported from MicrohaplotypeCNV's two-sided rule.

    The two regions are NOT complementary -- they are disjoint only when dup_sep >= 5. Evaluating
    them in order and taking the first match silently resolves every overlap toward "duplication",
    which is what a binary call does. Anything satisfying neither is reported as ambiguous and
    belongs in no numerator or denominator.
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

    A boxcar MEAN blurs a step by construction: a window straddling a breakpoint averages event
    with non-event sequence, so the called bound sits inside the truth and the run dies early.
    CNVs are step changes, so an edge-preserving smoother is the better match -- a median does not
    move off the plateau until more than half the window has crossed the boundary. It is also
    robust to a single spiking window, which on sWGA libraries is the dominant noise.

    Chunked over samples: the strided view is n_samples x n_out x k, which is 12 GB at
    1872 x 41k x 20 -- and 3.4 GB per 128-sample chunk once windows overlap (83k windows, 40
    tiles). The chunk is therefore sized from a byte budget rather than fixed, so doubling the
    window count or the tile count does not quietly quadruple peak memory.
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

    The run requirement is a genomic SPAN, not a window count. Windows slide one tile at
    a time, so neighbours share all but one tile of their data and are almost perfectly
    correlated -- "10 consecutive windows above threshold" is nearly free and called
    102k segments on 374 samples. Requiring the run to cover `min_span` bp instead means
    it has to persist across genuinely new sequence.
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
    """Split one contig's windows into runs uncrossed by a genomic gap larger than max_gap.

    The window set is core-only, so it has HOLES -- every centromere, subtelomere and internal
    hypervariable block is missing. Nothing downstream knew that: the sliding window walked
    column indices, so a window could average sequence from either side of a 13.8 kb excluded
    block as though it were contiguous, and call_runs would join across it and then measure the
    span as end-minus-start. On IMMERSE Uganda that turned two var-flank signals into a single
    30 kb "deletion" (Pf3D7_12_v3:759300-789450) whose middle third covscan had never measured,
    and it let min_span -- the specificity mechanism -- be satisfied by bracketing a gap rather
    than by evidence persisting across new sequence.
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
    """Per-contig sliding scan, block by contiguous block. Returns (segments, per-locus scorer).

    segments: list of (sample_idx, chrom, start, end, direction, peak_z, n_windows)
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
            # CENTRE from every sample, SPREAD from the reference samples only. Taking both
            # from the reference set makes the null a portrait of whichever library prep is
            # cleanest -- on IMMERSE the 94 cleanest are mostly one ID series, so every sample
            # of the other series scored as variant wherever the two series differ, producing
            # "CNVs" called in 380/374 samples. The cohort median is robust at CNV prevalences
            # well below 50%; the reference MAD keeps noisy samples from inflating the spread.
            centre = np.median(a, axis=0)
            spread = mad(a[ref])
            # FLOOR a degenerate spread, do not NaN it. Where the reference samples happen to be
            # identical, mad is 0; NaN-ing it made z NaN, and nan_to_num below turned that into
            # exactly 0 -- "perfectly normal" -- so no sample could ever be called there however
            # extreme it was. That is the same mistake as imputing a zero-depth window with the
            # column mean: a degenerate denominator is missing information, not evidence of
            # nothing. The floor is a fraction of the block's typical spread, so it is scale-aware.
            pos = spread[spread > 0]
            floor = float(np.median(pos)) * 1e-3 if pos.size else 1e-6
            spread = np.maximum(spread, floor)
            # Quality-matched null (cf. MicrohaplotypeCNV depth_null): one global spread is
            # simultaneously too tight for noisy samples and too loose for clean ones. A single
            # clean-sample spread made every noisy sample exceed it genome-wide -- 176 segments
            # per sample, with hotspots called in essentially every sample. Widen each sample's
            # null in proportion to its own genome-wide dispersion.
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

    The FOOTPRINT is first_breakpoint_start..second_breakpoint_end -- the span the event actually
    duplicates. Scoring must aggregate over exactly this, because signal-to-noise scales with how
    much of the real event you average: on the Uganda CRT dup the 42 kb footprint gives sep 6.34
    and 86% recall, the 78.8 kb call window 2.58 and 24%, the 3 kb gene body 3.41 and 42%, and the
    footprint padded by 20 kb 4.33 and 56%. Padding a mean is strictly harmful.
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

    This is the sharp statistic. The sliding-window segment caller answers "is there a coherent
    run here", which at a KNOWN locus is the weaker question -- a single 10 kb window has sep 2-5
    where the whole-footprint mean has 6.3, and scoring loci by segment overlap cost 44 points of
    recall (42% vs 86%) on identical inputs.

    Two refinements ported from MicrohaplotypeCNV:

    * `weights` -- combine windows by INFORMATION rather than flat-averaging them. A window with
      little coverage carries a noisier estimate and should not count equally; weighting by depth
      is the coverage analogue of their multi-probe combination. Matters most where a footprint has
      few windows or uneven coverage across it, which is exactly where covscan is weakest
      (hrp2/hrp3 have 3 core windows apiece).
    * `depth` -- a DEPTH-STRATIFIED null (see depth_null). A single centre/spread per group is too
      strict for deep samples and too lenient for shallow ones; these cohorts span 57-464x.

    Both are optional so the un-refined behaviour stays reachable and comparable.

    Returns (z, n_windows, null_spread, l2r) -- the baseline-centred log2 ratio comes back
    alongside the z so callers can report a copy number (see copy_number) rather than assume one.
    """
    cols = [j for (s, e, j) in by.get(chrom, []) if e > start and s < end]
    if not cols:
        return None, 0, float("nan"), None
    sub = lr[:, cols]
    if weights is not None:
        w = np.asarray(weights, dtype=float)[cols]
        w = np.where(np.isfinite(w) & (w > 0), w, 0.0)
        # CAP the weight. Weighting by raw depth lets the deepest windows dominate, and on an
        # sWGA-like sample the deepest windows ARE the amplification peaks -- unweighted-by-cap
        # depth weighting cost 7 points of recall on IMMERSE Uganda. Capping keeps the intended
        # effect (a thinly-covered window should count for less) without letting a spike take over.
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
    """Cohort-level recurrence -> candidate footprints, WITHOUT knowing breakpoints up front.

    Per-sample segment bounds are a poor footprint on their own: only ~half of carriers produce a
    segment at all, and bounds sit ~half a window inside the truth (a window straddling a
    breakpoint averages duplicated with non-duplicated sequence, so z falls before the edge).
    Pooling fixes both.

    A locus is NOT assumed to carry one event. MDR1 and plasmepsin routinely carry several distinct
    breakpoints within a single cohort, and collapsing them to one consensus would smear the bounds
    across their union and describe an event no sample actually has. So each recurrence run is
    split into bound-clusters first (carriers whose segments start and end within `bounds_tol` of
    each other) and a consensus emitted PER CLUSTER. CRT, which is near-homogeneous, simply yields
    one cluster.

    Consensus bounds come from the median of the cluster's members rather than their extremes,
    which is robust to the one carrier whose segment ran long.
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
    """Group segments whose start AND end agree within `tol` -- one group per distinct breakpoint."""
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
    """How cleanly a candidate splits a subgroup off, with NO truth labels.

    A real recurrent CNV is bimodal -- a subset well above threshold, everyone else tight at 0.
    A recurrent artifact gives a continuum. Score = (median of the called subgroup) / (spread of
    the rest), which is large only when both halves of that description hold.
    """
    hi = z >= z_call
    if hi.sum() == 0 or hi.sum() == len(z):
        return 0.0, int(hi.sum())
    rest = z[~hi]
    # Floor the denominator at ONE. The inputs are z-scores, so the background spread is 1 by
    # construction unless the null is degenerate -- and a 1e-6 MAD floor let it explode: the top
    # two Uganda candidates scored 113 and 110 against CRT's 9.35, which ranked them on how
    # collapsed their background was, not on how cleanly they separated. With the floor the score
    # is bounded by the actual z gap and reads as "null-SDs between the two groups".
    # (Flooring against the cohort-wide MAD instead does NOT work: where carriers are a minority
    # the full distribution's MAD is 0 as well, so the floor never engages.)
    spread = max(float(mad(rest)), min_spread)
    return float((np.median(z[hi]) - np.median(rest)) / spread), int(hi.sum())


def gene_depleted_windows(lr_row, cols, depth_frac: float):
    """(n windows at or below `depth_frac` of the sample median, minimum relative depth).

    For a DELETION the natural measure is raw relative depth, not a z-score: a deletion means no
    reads. Aggregating a z over a wider interval destroys that -- it averages the deleted gene
    windows with whatever intact sequence the interval also spans, which is exactly why the
    runway test fails when a breakpoint sits close to the gene (the runway is mostly intact
    pre-gene sequence and three deleted gene windows cannot pull the mean negative).

    Measured on the hrp cohort's short-stopping segments: all 8 real hrp3 deletions score 1.00
    here while all 6 hrp2 false positives score 0.00, against a runway z that spans -28.5 to -0.35
    for the hrp3 group alone and overlaps the hrp2 range entirely.

    Counted, not averaged as a FRACTION, because a deletion may remove only PART of the gene:
    D10's hrp2 breakpoint sits inside the gene, so its three windows read 0.91 / 0.23 / 0.00 --
    a fraction of 0.33, which a "half the gene" rule would reject even though D10 is a canonical
    hrp2 deletion. A fraction is also resolution-dependent: the same event scores differently at
    250 bp stepping than at 500 bp. One depleted window is one depleted window.

    Separation on the data available: D10 and all 8 hrp3 short-stoppers reach 0.00 minimum depth,
    while hrp2-intact strains (FCR3 0.91, HB3 0.98) and the 6 hrp2 false positives (0.30-0.78)
    stay well clear.

    `lr_row` is the sample's PRE-baseline log2 ratio (log2 depth / sample median), so 2**lr is the
    relative depth directly. Needs no null and no reference set.
    """
    if len(cols) == 0:
        return 0, float("nan")
    rel = np.power(2.0, np.asarray(lr_row)[cols])
    return int(np.sum(rel <= depth_frac)), float(np.min(rel))


def bound_concordance(members, a, b):
    """How much the carriers AGREE on where the event is. (median reciprocal overlap, MADs in bp)

    A real event is breakpoint-anchored, so every carrier's segment should cover nearly the same
    span; a recurrent artifact is a smear whose bounds land wherever each sample's noise happened
    to clear threshold. On IMMERSE Uganda one chr11 locus was rediscovered FOUR times at offset
    bounds with concordance 0.41-0.53 and start-MADs of 7.5-8 kb, while the clean deletions sat at
    0.88-0.98 with MADs under 1.5 kb -- so this is the strongest artifact discriminator discovery
    has that needs no truth labels.

    Use it to FILTER, not to weight: real events differ in how tight their breakpoints are (CRT
    scores 0.77 against clean deletions' 0.9+), so multiplying a separation score by concordance
    demotes exactly the hard real events discovery exists to surface.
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
    """Collapse nested candidates from different scan scales, keeping the RIGHT extent.

    A wide pass and a narrow pass disagree in two opposite ways and the fix differs:

    * the true event is NARROW and the wide pass swallowed non-event flanks -- the wide candidate
      is diluted and the narrow one is correct;
    * the true event is WIDE with a weak signal, and the narrow pass locked onto a strong
      sub-region -- the narrow candidate is a fragment and the wide one is correct.

    Signal strength cannot separate these: the narrow candidate is the stronger one in BOTH.
    What separates them is the ANNULUS -- the sequence inside the wide candidate but outside the
    narrow one. If the event really extends that far the annulus is elevated too; if the wide pass
    merely over-reached, it is not. So the annulus is scored directly.

    `annulus_z(chrom, a, b, carriers)` must return the carriers' median z over [a,b).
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
        # the annulus carries the event too -> the wide extent is real; otherwise the wide pass
        # over-reached and the narrow bounds are the event.
        if za is not None and abs(za) >= keep_larger_frac * abs(narrow["sep"]):
            if kept is narrow:
                out[out.index(kept)] = wide
        else:
            if kept is wide:
                out[out.index(kept)] = narrow
    return out


def dedupe_candidates(cands, key_chrom, key_a, key_b, key_dir, frac: float = 0.5):
    """Drop a candidate that reciprocally overlaps an already-kept (higher-ranked) one.

    discover_footprints emits one candidate per recurrence run, and a broad locus produces several
    overlapping runs at offset bounds -- the same chr11 event appeared four times in the Uganda
    list, padding it and pushing real loci down. Input must already be in the desired rank order.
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
    """Genes whose BODY the candidate overlaps -- the only claim that means "we hit this gene".

    Kept strictly separate from footprint-span matching. A catalogued footprint can run tens of kb
    from its gene (MDR1's reach 85 kb, plasmepsin's 40 kb), so labelling a candidate by the
    footprint it touches produced reports saying "MDR1" for something nowhere near MDR1 -- two of
    Uganda's three apparent known-locus hits were that, at 24-29% carrier concordance, while the
    one real hit (GCH1) spanned the gene with 84-93%.
    """
    return sorted({g for g, c, _ca, _cb, gs, ge in creg
                   if c == chrom and b > gs and a < ge})


def footprint_capture(chrom, a, b, known):
    """Best (footprint_id, gene, fraction OF THAT FOOTPRINT the candidate covers).

    Reported alongside -- not instead of -- gene-body overlap, because a de-novo candidate that
    swallows a good chunk of a catalogued event is worth chasing even when it misses the gene
    itself. `frac` is of the FOOTPRINT, so a candidate covering most of a known span scores high
    however wide the candidate is.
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
    """known | novel_boundary | novel_locus for a discovered footprint.

    The point of discovery is not to re-find what we already listed: a candidate that overlaps a
    known footprint but bounds differently is the interesting case -- that is how a new breakpoint
    at an already-known locus announces itself, which is exactly how the Uganda CRT event differed
    from the catalogued ones.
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

    `dup_l2r` is the expected log2 ratio of the event, and it feeds dup_sep and hence the per-locus
    threshold. One global value is a claim that every locus amplifies by the same amount, which is
    false: measured on TRUTH-CONFIRMED carriers, CRT sits at 0.87 (global 602, monoclonal-selected,
    n=46) while MDR1 is 1.14 (n=188) and plasmepsin2 1.42 (n=132) -- their amplifications commonly
    reach 2.2-2.7 copies.

    Measure this on truth-confirmed carriers ONLY. Taking every sample above z_call instead pools
    in the false positives of cohorts where the locus has no true carriers, and those sit near
    cn 1.15: doing that made CRT read 0.25 rather than 0.87, i.e. inverted the answer.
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

    Add-on loci that are NOT call_regions.onebased.tsv entries: scored by covscan (and hetblock) but never
    given a gCNV interval, a naivecov footprint, an Fws exclusion or a `final_call` row of their own.
    The `lines` column is a comma-separated opt-in (this reader takes rows naming `covscan`); a row
    with no `lines` is taken by every consumer.

    For these loci the region IS the event span, so each row also yields a SYNTHETIC footprint over
    call_start..call_end. That is the whole point: covscan scores a footprint by aggregate z over
    exactly the duplicated sequence, which is what lets a diffuse event be seen at all -- the chr11
    13-11++ duplication is carried by 96 of 1617 samples yet no single kilobase is shared by enough
    of them for the recurrence-based discovery pass to reach its floor. Catalogued loci keep the
    distinction between a wide call window and a narrower footprint; here they coincide.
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
    p.add_argument("--call-regions", help="call_regions.onebased.tsv (kept for compatibility)")
    p.add_argument("--neutral-samples",
                   help="1-col file of sample ids KNOWN to be CNV-negative at the scored loci. The "
                        "per-group null prefers these: reference selection is otherwise on library "
                        "DISPERSION alone, which does not keep carriers out (a 29-sample group with "
                        "21 carriers built 70%% of its reference set from them). Preference, not "
                        "filter -- a group whose neutrals cannot supply --ref-min-n falls back to "
                        "dispersion alone rather than starving the null. Same list gCNV trains on.")
    p.add_argument("--ref-neutral-floor", type=int, default=10,
                   help="minimum known-neutral samples for the null to be built from neutrals ONLY, "
                        "even when that is fewer than --ref-min-n. A small clean null beats a large "
                        "contaminated one: on the 2204-sample run a 94-sample cluster that was 78%% "
                        "hrp3 carriers took 89 references and drove its carriers' chr11 z to 0.21, "
                        "while a 21-sample cluster with a 5-sample reference set scored 6.53.")
    p.add_argument("--extra-regions",
                   help="assets/extra_regions.onebased.tsv -- ADD-ON loci scored by covscan but absent from "
                        "call_regions.onebased.tsv, each also scored as a footprint over its own span. Rows "
                        "opt in via the `lines` column. Use for an event a recurrence-based "
                        "discovery pass cannot reach: the chr11 13-11++ duplication is carried by "
                        "96/1617 samples but its per-sample bounds scatter, so no kilobase clears "
                        "the discovery floor -- while its 70 kb aggregate separates carriers at "
                        "median z 8.8 (cn~1.90) against -0.1 (cn~1.00) for everyone else.")
    p.add_argument("--footprints",
                   help="breakpoints_tandem.onebased.tsv -- event spans to score by aggregate. Scoring a "
                        "locus by its call window or gene body instead costs 40-60 points of "
                        "recall; the footprint is what the event actually duplicates.")
    p.add_argument("--discover", action="store_true",
                   help="also derive recurrent footprints from the cohort itself and rank them by "
                        "how cleanly they split a subgroup off, so a NEW breakpoint at a known "
                        "locus (or a wholly new locus) surfaces without being catalogued first")
    p.add_argument("--discover-tiles", type=int, default=15,
                   help="scan resolution for DISCOVERY only, independent of the calling pass. "
                        "otherwise reuses the coarse genome-wide pass, which is tuned for "
                        "specificity and structurally cannot see an attenuated event: CRT's 42 kb "
                        "footprint yields 8-16 segments on IMMERSE Uganda against the 12-18 that "
                        "--discover-min-frac requires, so at 20/20000 CRT never enters the "
                        "candidate list under ANY QC gate or GC setting. 15/12000 recovers it "
                        "(rank 16, bounds 412850-431600 -- a tight core inside the known "
                        "398898-441000 dup) and is free on the 1,872-sample control cohort: 64 "
                        "candidates vs 66, and 14 known footprints matched vs 11. It widens what "
                        "discovery CAN see; it does not make a hard locus rank well.")
    p.add_argument("--discover-min-span", type=int, default=12000,
                   help="run requirement for the discovery scan, independent of --min-span")
    p.add_argument("--median-callable", action="store_true", default=True,
                   help="keep a window when its MEDIAN depth across samples clears "
                        "--min-window-depth, instead of requiring --min-callable-frac of samples "
                        "to clear it. The fraction rule selects on outcome: a real deletion "
                        "polymorphism fails it by being real, since carriers read zero. That "
                        "silently removed every chr13 window past 2.807 Mb on the hrp cohort, so "
                        "hrp3 had no windows at all and covscan reported `none` for all 1,617 "
                        "samples -- a blind spot indistinguishable from a clean negative.")
    p.add_argument("--no-median-callable", dest="median_callable", action="store_false",
                   help="restore the fraction rule (see --median-callable)")
    p.add_argument("--segment-del-telomere-dist", type=int, default=150000,
                   help="a gene qualifies for --segment-del-reach only when it lies within this "
                        "distance of the nearer contig end. The reach assumes the deletion "
                        "continues to the telomere, which is meaningless mid-chromosome. 150 kb "
                        "sits in the wide gap between the subtelomeric deletion loci (hrp3 84 kb, "
                        "hrp2 98 kb) and everything else (plasmepsin2 293 kb, MDR1 381, CRT 403, "
                        "GCH1 974, K13 1198). NOT gated on the region-class file: every call "
                        "region reads `Core` there, hrp2 and hrp3 included.")
    p.add_argument("--segment-del-reach", type=int, default=5000,
                   help="how far a DELETION segment may stop short of the gene and still count, "
                        "on the interior-facing side only. Asymmetric on purpose: a segment "
                        "approaching from the interior and dying near a subtelomeric gene is "
                        "evidence (the rest is unmeasurable and the deletion runs to the "
                        "telomere), whereas one sitting beyond the gene is not (a deletion "
                        "starting past the gene leaves it intact).")
    p.add_argument("--depth-pseudocount", type=float, default=0.0,
                   help="form (depth + c)/(median + c) instead of flooring the ratio. Cannot "
                        "produce a non-positive ratio, so nothing is discarded or imputed, and "
                        "unlike a flat floor it KEEPS the depth information: zero coverage at 100x "
                        "median lands at log2 -6.7 while zero at 10x lands at -3.5. Takes "
                        "precedence over --zero-floor-ratio.")
    p.add_argument("--zero-floor-ratio", type=float, default=0.05,
                   help="floor the depth/median ratio here instead of discarding non-positive "
                        "values. Without it a zero-depth window -- a complete deletion, the "
                        "strongest signal there is -- becomes NaN and is imputed with the COLUMN "
                        "MEAN, i.e. read as average. 0.01 puts a fully deleted window at log2 "
                        "-6.6, comparable in magnitude to a duplication's +1. Set 0 to restore "
                        "the old NaN-and-impute behaviour.")
    p.add_argument("--overlap-stride", type=int, default=1,
                   help="when the coverage was built with OVERLAPPING windows, take every Nth "
                        "window back for the paths that prefer non-overlapping geometry -- the "
                        "footprint aggregate, the coarse scan and discovery -- while the per-locus "
                        "FINE scan keeps every window. At step = size/2, stride 2 recovers exactly "
                        "the flat window set, so one coverage pass serves both. Measured on IMMERSE "
                        "Uganda the segment line is unchanged by overlap (1 TP either way) while "
                        "the footprint line and discovery are not. HOWEVER this does NOT restore "
                        "flat behaviour: measured, stride 2 reproduced the stepped result exactly "
                        "(24 TP/12 FP, GCH1 still absent), because the damage is UPSTREAM of the "
                        "scans -- in the GC-corrected matrix itself, not in scan geometry. Kept "
                        "because the routing is sound and someone will try this idea; do not "
                        "expect it to recover a flat run.")
    p.add_argument("--window-size", type=int,
                   help="window width used to build the coverage (for --tiles rescaling only)")
    p.add_argument("--window-step", type=int,
                   help="window start spacing used to build the coverage. When it is smaller than "
                        "--window-size the windows OVERLAP, so --tiles/--fine-tiles/--discover-"
                        "tiles are rescaled automatically to hold the same genomic span.")
    p.add_argument("--discover-smoother", choices=("mean", "median"),
                   help="smoother for the DISCOVERY scan only (default: --smoother). They want "
                        "different things: a median sharpens per-sample calling on overlapping "
                        "windows (hrp2 PPV 38->44, hrp3 85->86) but costs discovery a real locus "
                        "-- the mean list's GCH1 candidate spans the gene body with 157 carriers, "
                        "bound concordance 0.94, and 68% of those carriers independently called "
                        "GCH1-dup, and the median list drops it.")
    p.add_argument("--smoother", choices=("mean", "median"), default="mean",
                   help="how consecutive windows are combined in the sliding scan. A mean blurs "
                        "step edges; a median preserves them and shrugs off a single spiking "
                        "window (the dominant sWGA noise). Costs runtime.")
    p.add_argument("--segment-del-depth-frac", type=float, default=0.10,
                   help="a gene window counts as DELETED when its depth falls to this fraction of "
                        "the sample median. With --segment-del-min-depleted this replaces the "
                        "runway z-test for admitting a short-stopping deletion segment: on the hrp "
                        "cohort it separates perfectly (all 8 real hrp3 deletions 1.00, all 6 hrp2 "
                        "false positives 0.00) where the runway z overlaps completely.")
    p.add_argument("--segment-del-min-windows", type=int, default=1,
                   help="how many of the gene's windows must sit at deletion-level depth. A COUNT, "
                        "not a fraction: a deletion may remove only part of the gene (D10's hrp2 "
                        "breakpoint is inside it, leaving the 5' third intact), and a fraction is "
                        "resolution-dependent besides. 0 disables the depth test and falls back to "
                        "--segment-del-gap-z.")
    p.add_argument("--segment-del-gap-z", type=float, default=3.0,
                   help="a deletion segment stopping short of the gene is admitted only if the "
                        "runway it would cross (segment end THROUGH the gene) is itself depleted "
                        "to this z. Without it the reach is a bare assumption; with it the "
                        "assumption is refutable, and the refutation is what separates the loci -- "
                        "recovered hrp3 deletions score -23.6 to -3.6 there, hrp2 false positives "
                        "-2.8 to -0.2 -- BUT those hrp3 figures were the 6 most-negative of 8; "
                        "over all 8 the range is -28.5 to -0.35 and OVERLAPS the hrp2 range "
                        "entirely. The two it drops have a breakpoint close to the gene, so their "
                        "runway is mostly intact pre-gene sequence. A blunt instrument that earns "
                        "its place on net, not a clean discriminator.")
    p.add_argument("--segment-gene-tol", type=int, default=500,
                   help="breakpoint-attenuation tolerance when matching a de-novo segment to a "
                        "gene. A dup must SPAN THE WHOLE gene body, a del need only touch part of "
                        "it -- that is how the biology works, and a symmetric overlap rule let 80 "
                        "of 96 hrp2 false positives in (real deletions starting ~2 kb distal to "
                        "the gene). One window wide by default, since a window straddling a "
                        "breakpoint averages event with non-event sequence.")
    p.add_argument("--max-window-gap", type=int, default=1000,
                   help="a genomic gap larger than this breaks the scan into separate blocks. The "
                        "window set is core-only and therefore full of holes; without this a "
                        "sliding window averages across an excluded region and a run joins over "
                        "it, so min_span gets satisfied by bracketing a gap instead of by "
                        "evidence persisting across new sequence.")
    p.add_argument("--discover-scales",
                   help="comma-separated tile counts for MULTI-SCALE discovery, e.g. '15,40,80'. "
                        "Detection power scales with window width while breakpoint precision "
                        "scales inversely, so one pass cannot serve both: CRT is invisible to a "
                        "4 kb window (z 2-3) and clears z=4 in 73%% of carriers at 30 kb. Each "
                        "scale gets --discover-min-span scaled by the same ratio. Nested "
                        "candidates from different scales are merged by scoring the ANNULUS -- "
                        "see merge_scales. Default: the single --discover-tiles pass.")
    p.add_argument("--discover-annulus-frac", type=float, default=0.5,
                   help="a wide candidate keeps its extent when the annulus it adds carries at "
                        "least this fraction of the narrow candidate's separation")
    p.add_argument("--discover-dedupe-frac", type=float, default=0.5,
                   help="collapse candidates overlapping an already-kept one by this reciprocal "
                        "fraction; 0 disables")
    p.add_argument("--discover-min-concordance", type=float, default=0.0,
                   help="drop candidates whose carriers disagree on bounds below this median "
                        "reciprocal overlap (see bound_concordance). 0 = report everything and "
                        "let the column decide. 0.6 cut the Uganda list from 19 to 13 and moved "
                        "CRT from rank 16 to 9, but it is a real filter -- keep it off unless "
                        "you have checked your own loci survive it.")
    p.add_argument("--discover-bin", type=int, default=1000)
    p.add_argument("--discover-bounds-tol", type=int, default=10000,
                   help="bp within which two carriers' segment bounds count as the SAME breakpoint. "
                        "A locus can carry several distinct events in one cohort (MDR1, plasmepsin); "
                        "merging them would describe a span no sample actually has.")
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
                   help="drop control windows noisier than this IN THIS COHORT")
    # Per-sample noise gate. Absolute first so it means the same thing across cohorts and a clean
    # cohort loses nobody; the outlier arm catches a sample far worse than its own group.
    # Ported from MicrohaplotypeCNV. Both default ON: a single null per group is too strict for
    # deep samples and too lenient for shallow ones, and flat-averaging windows ignores that a
    # thinly-covered window carries a noisier estimate.
    p.add_argument("--no-depth-null", dest="depth_null", action="store_false",
                   help="use one centre/spread per group instead of a depth-stratified null")
    # OFF by default on the evidence: weighting cost 4 points of recall on Uganda (91% -> 87%)
    # for ~1 point of FP, capped or not. In a hyperamplified sample the deepest windows ARE the
    # amplification peaks, so depth weighting weights the artifact. Revisit on a cohort with real
    # depth heterogeneity -- Uganda's windows are uniformly well covered (median 170x).
    p.add_argument("--depth-weight", dest="depth_weight", action="store_true",
                   help="weight footprint windows by depth instead of averaging flat")
    p.add_argument("--depth-weight-cap", type=float, default=2.0,
                   help="cap each window's weight at this multiple of the footprint's median "
                        "window depth; 0 disables the cap (raw depth weighting)")
    p.add_argument("--gc-fasta",
                   help="reference FASTA. Enables per-sample GC correction: P. falciparum's ~19% "
                        "GC genome makes coverage unusually GC-sensitive, and the bias is a "
                        "per-sample library property the shared group baseline cannot remove.")
    p.add_argument("--gc-bins", type=int, default=20,
                   help="GC quantile bins for the correction")
    p.add_argument("--gc-min-bin", type=int, default=50,
                   help="minimum windows per GC bin; below it the bin is left uncorrected")
    p.add_argument("--gc-fit-controls", action="store_true",
                   help="fit the GC trend on control windows only. Sound in principle (a real "
                        "amplification otherwise helps set the bin median that is subtracted from "
                        "it) but it measured no better on the 1,872-sample control cohort -- "
                        "+1 point MDR1 recall, -2 PPV, and 5x more residual GC correlation, "
                        "because 76% of windows are already controls. Kept for cohorts with a "
                        "heavier amplification burden, where the argument should start to bite.")
    p.add_argument("--ploidy", type=int, default=1,
                   help="baseline copies for cn_est (1 for the haploid blood-stage genome)")
    p.add_argument("--footprint-rank", choices=("z", "fit"), default="z",
                   help="How the per-sample footprint is chosen at a locus with several catalogued "
                        "spans. 'z' is what every published run used. 'fit' ranks on the "
                        "copy-estimate deviation and REQUIRES --footprint-fit-margin over the "
                        "runner-up, else it falls back to the z winner -- see select_footprint().")
    p.add_argument("--footprint-fit-margin", type=float, default=0.0,
                   help="with --footprint-rank fit, copies by which the best-fitting span must beat "
                        "the runner-up before its verdict is taken (0 = no correction, pure argmax)")
    p.add_argument("--emit-footprints", action="store_true",
                   help="also write <prefix>_footprints.tsv.gz: every (sample, gene, footprint) row "
                        "BEFORE selection, so a selection rule can be scored offline")
    p.add_argument("--footprint-rank-min-windows", type=int, default=6,
                   help="a footprint below this many windows cannot win the per-sample footprint "
                        "selection on fit (guards a high cn_est posted on 2 windows of noise)")
    p.add_argument("--svd-mode", choices=("auto", "always", "never"), default="auto",
                   help="auto = denoise only groups whose coverage_class is 'uniform'. The effect "
                        "flips sign with coverage evenness: +11 points of recall on clean groups, "
                        "FP 8%%->38%% on an sWGA cohort.")
    p.add_argument("--svd-k", type=int, default=5,
                   help="remove this many shared sample-level components, fitted on CONTROL "
                        "windows only so a recurrent CNV cannot define a component and then be "
                        "subtracted as one. 0 = off.")
    p.add_argument("--depth-bins", type=int, default=15,
                   help="log10-depth quantile bins for the null (falls back to flat if too few "
                        "reference samples per bin)")
    # OFF by default: the empirical level is the median z of samples above z_call, which on a
    # clean cohort is contaminated by the very false positives the ambiguous zone excludes -- it
    # dragged global PPV from 100% to 64%. The theoretical level is self-consistent and gave the
    # best operating point measured anywhere (72% recall, 0.0% FP, PPV 100%).
    p.add_argument("--empirical-dup-level", dest="empirical_dup_level", action="store_true",
                   help="set the dup level from the median z of elevated samples rather than "
                        "dup_l2r / null spread")
    p.add_argument("--dup-level-min-n", type=int, default=10,
                   help="elevated samples needed before the empirical dup level is trusted")
    p.add_argument("--dup-l2r", type=float, default=0.9,
                   help="expected log2 ratio of the event, used for dup_sep and hence the per-locus "
                        "threshold. 0.9 is a 1->2 copy change; raise it where amplifications are "
                        "commonly multi-copy (MDR1 positives sit nearer 3 copies).")
    p.add_argument("--z-below-dup", type=float, default=2.0,
                   help="a sample is a confident NEGATIVE only if it also sits this far below the "
                        "two-copy level; between the two bands it is reported ambiguous")
    p.add_argument("--min-headroom", type=float, default=1.5,
                   help="headroom below dup_sep required before z_call is used as-is; otherwise "
                        "the locus threshold falls back to dup_sep/2")
    p.add_argument("--qc-max-disp", type=float, default=0.45,
                   help="dispersion above this = 'noisy' (its calls are flagged, never deleted)")
    p.add_argument("--qc-marginal-disp", type=float, default=0.35)
    p.add_argument("--qc-outlier-z", type=float, default=4.0,
                   help="also 'noisy' if this many MADs above the group's own median dispersion")
    # Group null quality, from the subsample sweep (FP 0.55 at 6 reference samples, 0.09 at 62,
    # 0.036 at 255+; recall flat above n=50, so what a bigger reference buys is specificity).
    p.add_argument("--null-full-n", type=int, default=100,
                   help="reference samples needed before a group's calls carry full weight")
    p.add_argument("--null-provisional-n", type=int, default=25,
                   help="below this the group's null is not meaningful and calls are 'unusable'")
    p.add_argument("--swga-autocorr-hi", type=float, default=0.80,
                   help="group median lag-1 autocorrelation at or above this = sWGA")
    p.add_argument("--swga-autocorr-lo", type=float, default=0.75,
                   help="at or below this = not sWGA; between the two = unknown")
    p.add_argument("--subtelo-terminal-bp", type=int, default=70000,
                   help="bp at each contig's core terminus used for the integrity metric")
    p.add_argument("--subtelo-z-degraded", type=float, default=3.0,
                   help="subtelo_z at or below -this flags the sample's subtelomeres as degraded")
    p.add_argument("--min-callable-frac", type=float, default=0.9)
    p.add_argument("--min-window-depth", type=float, default=1.0)
    p.add_argument("--out-prefix", default="covscan")
    p.add_argument("--emit-windows", action="store_true",
                   help="also write the full per-sample SLIDING z track (large)")
    p.add_argument("--emit-track", action="store_true",
                   help="write a per-window coverage track: the analogue of gCNV's denoised copy "
                        "ratio, at window resolution rather than per base. Carries the raw "
                        "per-window copy ratio, a smoothed trace, and a per-window z, so a plot "
                        "shows both what was CALLED and what merely leaned -- sub-threshold signal "
                        "worth a second look is invisible in the segment BED by construction.")
    p.add_argument("--emit-track-bed",
                   help="restrict --emit-track to these regions (BED), overriding the default "
                        "scope of the call regions +/- --fine-pad.")
    p.add_argument("--rescue-small", dest="rescue_small", action="store_true", default=True,
                   help="SMALL-COHORT RESCUE (default on). A group with fewer than --ref-min-n "
                        "reference samples borrows the reference samples of the most similar "
                        "well-powered group to build its null. One-directional: the donor's own "
                        "null never sees the recipient's samples. Measured on the control cohort, "
                        "MDR1: a group whose own reference set was 70%% carriers went from 1/21 to "
                        "12/21 true carriers at zero false positives; a second small group's false "
                        "positives fell 11 -> 7 with both true carriers kept.")
    p.add_argument("--no-rescue-small", dest="rescue_small", action="store_false")
    p.add_argument("--rescue-min-similarity", type=float, default=0.7,
                   help="minimum centroid correlation between recipient and donor. NOT optional "
                        "-- see pick_donor() -- and 0.7 rather than 0.5 because a MARGINAL match "
                        "is also harmful: at r=0.65 a group gained only false positives, where "
                        "0.78 and 0.83 gained 10 true ones and lost false ones.")
    p.add_argument("--rescue-min-donor-ref", type=int, default=100,
                   help="a donor must itself rest on at least this many reference samples")
    p.add_argument("--rescue-weight-cap", type=float, default=0.9,
                   help="cap on the rescued group's null_weight, so a borrowed null never reads "
                        "as good as a native full one while still clearing integrate's gate")
    p.add_argument("--artifact-blacklist",
                   help="BED of known reference-mapping artifact loci (col 4 = reason). Discovery "
                        "candidates overlapping one are DROPPED -- the only place covscan removes "
                        "rather than annotates, because the evidence is about the locus, not the "
                        "sample: these regions hold their carrier fraction across independent "
                        "cohorts and populations, which a real segregating polymorphism does not. "
                        "Built by bin/build_covscan_blacklist.py from per-cohort discovery runs.")
    p.add_argument("--keep-blacklisted", action="store_true",
                   help="keep blacklisted candidates, annotated in artifact_blacklist rather than "
                        "dropped -- for auditing the blacklist itself")
    p.add_argument("--paralog-bed",
                   help="annotate discovery candidates with the number of PARALOG genes they "
                        "overlap. Paralogous sequence is where a coverage scan mis-maps, and the "
                        "enrichment is large: across four cohorts 48%% of novel candidates overlap "
                        "a paralog against 9%% of the catalogued loci. Annotation, not a filter -- "
                        "a real event can sit next to a paralog.")
    p.add_argument("--emit-track-genome", action="store_true",
                   help="emit the track over the WHOLE scanned genome rather than the call "
                        "regions. Expensive: n_samples x n_windows rows -- 77M for 1,872 samples "
                        "at 500 bp. Only for a genome-wide browse.")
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

    # keyword form on purpose: this used to pass median_callable positionally, and a parameter
    # added ahead of it in build_matrix rebound it without a word from the type checker.
    samples, windows, matrix = build_matrix(files, args.min_callable_frac,
                                            args.min_window_depth,
                                            use_median=args.median_callable)

    # A sliding window of N tiles spans N*step + (window - step) bp, so OVERLAPPING windows shrink
    # the genomic span of every --tiles setting. Rescale rather than making the caller do it: the
    # coupling is invisible and silently halves the effective span at step = window/2, which is
    # exactly the mistake that makes a stepped run incomparable to a flat one.
    if args.window_step and args.window_size and args.window_step < args.window_size:
        f = args.window_size / float(args.window_step)
        # With --overlap-stride the coarse and discovery scans run on the NON-overlapping view, so
        # only the fine per-locus scan -- the one that keeps every window -- needs rescaling.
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
    # kept from the raw counts: per-sample depth drives the depth-stratified null, per-window mean
    # depth weights the footprint aggregate by information rather than averaging windows flat
    sample_depth = np.median(matrix, axis=1)
    window_depth = matrix.mean(axis=0)
    print(f"covscan: {len(samples)} samples x {len(windows)} windows", file=sys.stderr)


    # Non-overlapping view for the footprint / coarse / discovery paths. `by_flat` carries the
    # ORIGINAL column indices so aggregate_z still reads the full matrix; `flat_cols` is for the
    # scans, which index a submatrix.
    stride = max(1, args.overlap_stride)
    if stride > 1:
        # Stride WITHIN each contiguous block, from that block's first window. Global index
        # striding is wrong: every core block restarts its tiling, so a block holding an odd
        # number of overlapping windows throws the next block onto the offset phase. Measured on
        # IMMERSE Uganda, `stepped[0::2]` differed from the true flat set at 16,610 of 41,714
        # windows -- 40% of the genome taken 250 bp out of phase. Per-block striding reproduces
        # the flat tiling exactly, because both tilings start at the same block start.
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
    # last measured coordinate per contig -- used to decide which side of a gene faces the
    # telomere, i.e. which side runs out of measurable sequence first
    contig_len = {c: max(w[1] for w in ws) for c, ws in by.items()}
    ctrl_all = overlapping_columns(by, read_bed(args.control_bed))
    if not ctrl_all:
        print("covscan: no control windows overlap the window set -- check --control-bed",
              file=sys.stderr)
        return 1

    # Donor similarity is measured on the PRE-GC matrix, and that is not an accident of ordering.
    # GC correction removes a per-sample trend that is a large part of what makes two prep groups
    # resemble each other, so measuring afterwards understates the resemblance badly: a pair the
    # clustering scores at 0.82 reads 0.45 post-GC, which silently pushed the single best rescue
    # candidate below the floor. Cheap to take here -- one median per group, no copy of lr.
    pre_gc_groups = read_manifest(args.cohort_manifest, samples)
    centroids = {g: group_centroid(lr[np.where(pre_gc_groups == g)[0]])
                 for g in sorted(set(pre_gc_groups))}

    # BEFORE grouping and before the baseline: the trend is per-sample, so it has to come off
    # per-sample. See gc_correct for why this ordering is not the SVD mistake repeated.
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

    # Everything below is computed WITHIN a prep group. Coverage bias is a property of the
    # library prep, so a cohort mixing preps (the global set mixes WGA and sWGA) has no
    # single meaningful null -- pooling made prep membership the dominant signal and the
    # scan fired on it. Groups come from the clustering manifest; absent one, a single group.
    groups = read_manifest(args.cohort_manifest, samples)
    sizes = collections.Counter(groups)
    small = {g for g, n in sizes.items() if n < args.min_group_n}
    if small:
        print(f"covscan: pooling {len(small)} group(s) below --min-group-n "
              f"({', '.join(sorted(small))})", file=sys.stderr)
        groups = np.array(["pooled" if g in small else g for g in groups])
        pooled_rows = np.where(np.isin(pre_gc_groups, list(small)))[0]
        for g in small:
            centroids.pop(g, None)
        if len(pooled_rows):
            centroids["pooled"] = group_centroid(lr[pooled_rows])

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
    # per-group (row indices, control baseline, reference mask) -- the footprint aggregate and the
    # discovery pass both re-score spans against the SAME per-group null the scan used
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
    # Known-neutral mask, aligned to `samples`. None when no list was supplied, in which case the
    # null is selected on dispersion alone exactly as before.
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
        # ORDER MATTERS, and follows MicrohaplotypeCNV: centre on the control baseline FIRST,
        # then denoise, then score. Denoising before centring double-corrects -- once the
        # components fitted on the control windows are removed, the control aggregate is ~0 by
        # construction, so subtracting it again injects noise (that mistake took CRT FP from
        # 8% to 24% on Uganda). `corr` is the baseline-corrected, optionally denoised matrix;
        # everything downstream scores against it with a zero baseline.
        base = sub[:, ctrl].mean(axis=1)
        corr = sub - base[:, None]
        # SVD is gated on the group's COVERAGE CLASS, because its effect flips sign with it: on
        # clean groups removing shared components lifted CRT recall 68% -> 79% at unchanged 0% FP,
        # while on the all-sWGA cohort it took FP from 8% to 38%. The mechanism is that denoising
        # tightens the reference spread; where the removed components are shared prep structure
        # that is legitimate, but where they are per-sample sWGA spikes the target regions keep
        # noise the null has shed and every z inflates.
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

        # PASS 1 -- coarse genome-wide discovery. Wide windows make the null tight and the
        # run requirement expensive, which is where specificity lives (global FP <1%).
        # Coarse scan on the NON-overlapping view when the coverage overlaps -- see
        # --overlap-stride. tiles/min_span are already expressed for that geometry.
        c_lr, c_win = (corr[:, flat_cols], flat_windows) if by_flat else (corr, windows)
        segs, zprof = scan(c_lr, c_win, zero, r, d, args.tiles, args.z_call, args.min_span,
                           args.max_window_gap, args.smoother)
        for si, chrom, a, b, direction, peak, n in segs:
            segments.append((int(gi[si]), chrom, a, b, direction, peak, n))

        # Discovery gets its own genome-wide scan when asked for one, rather than reusing the
        # segments the coarse pass emits -- see --discover-tiles. Only run when it would differ.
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

        # PASS 2 -- fine targeted rescan over the call regions only. One window size cannot
        # serve both: at tiles=20 CRT recall is 68% and GCH1 3%, at tiles=8 they are 86% and
        # 24%, but the fine setting costs genome-wide specificity. Restricting the fine pass
        # to known loci buys the recall without paying for it everywhere.
        if fine_cols:
            segs_f, _ = scan(corr[:, fine_cols], fine_windows, zero, r, d,
                             args.fine_tiles, args.z_call, args.fine_min_span,
                             args.max_window_gap, args.smoother)
            for si, chrom, a, b, direction, peak, n in segs_f:
                fine_segments.append((int(gi[si]), chrom, a, b, direction, peak, n))
        if args.emit_track:
            # PER-WINDOW copy ratio: cr = 2**l2r is directly comparable to gCNV's dCR (haploid, so
            # 1.0 = one copy). `l2r_smooth` is the same signal averaged over --fine-tiles windows,
            # which is what the eye wants on a genome plot; `z_win` says how far this one window
            # sits from the cohort's reference samples, so a locus that leaned without clearing
            # threshold still reads on the page.
            # Default scope is the call regions plus --fine-pad, not the genome: the plot a
            # reviewer wants is of a locus, and genome-wide is n_samples x n_windows rows (77M at
            # 1,872 samples). --emit-track-bed names other regions, --emit-track-genome takes all.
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
                        # covscan_qc rides along so a plot can grey out the samples whose calls
                        # are not trusted. They stay IN the track deliberately: the gate blocks
                        # calling, not looking, and a reviewer with a locus in mind can still see
                        # what the coverage does there.
                        fo.write("sample\tcohort\tcovscan_qc\tchrom\tstart\tend\tcr\tl2r"
                                 "\tl2r_smooth\tz_win\n")
                        wrote_track = True
                    for k, c in enumerate(tcols):
                        ch, ws_, we_ = windows[c]
                        for si in range(corr.shape[0]):
                            v = corr[si, c]
                            if not np.isfinite(v):
                                continue
                            # cr is relative to the REFERENCE SAMPLES' level AT THIS WINDOW, not
                            # to the sample's own control-window mean. Without that subtraction a
                            # region of below-average mappability plots as a deletion in every
                            # sample: normal samples read cr 0.495 at CRT, where the correct
                            # answer is 1.0 and a carrier is ~2. This is what makes the track the
                            # analogue of gCNV's dCR, whose "expected" is also region-specific.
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
    # A small group fails in TWO ways, and only one of them is low power. The other is
    # CONTAMINATION: reference_samples selects on dispersion, not CNV status, so in a 29-sample
    # group where 21 samples carry the same duplication, 70% of the "references" are carriers and
    # the null centre sits at carrier level -- which suppresses exactly the signal being scored.
    # Borrowing a similar, well-powered group's references fixes both. Measured on the control
    # cohort at MDR1: that group went from 1/21 to 12/21 true carriers at zero false positives,
    # and a second small group's false positives fell 11 -> 7 with both true carriers kept.
    #
    # ONE-DIRECTIONAL by construction. Merging the two groups symmetrically instead moved the
    # DONOR -- 19 of its 1009 MDR1 calls flipped -- so the recipient's samples never enter the
    # donor's null, only the reverse.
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
                # Distinct from a large group's plain "own": this group WANTED a donor and no
                # group in the run resembles it. Measured across three cohorts, forcing the best
                # available donor on these seven groups bought ONE extra true positive for
                # THIRTY-FOUR false ones, so they are left uncalled by design. Their own null is
                # often not even wrong -- one such group scores 2 of 3 known carriers at zero FP;
                # what excludes them is the weight gate. The track still carries them for review.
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
            # Rebuild the pooled group FROM THE RAW ROWS rather than stacking the two groups'
            # already-corrected matrices. Stacking is wrong and quietly so: each group's rows were
            # centred on its own control baseline and denoised (or not) on its own coverage class,
            # so the recipient's residual scale does not match the borrowed null's. That version
            # rescued one group and DESTROYED another -- 2/2 true carriers to 0/2 -- while looking
            # perfectly reasonable in the log. Everything below is what a normal group does, on
            # recipient rows plus the donor's reference rows.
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
        """null_weight, capped for a borrowed null. A rescued group's reference count is real --
        the null does rest on that many samples -- but they are not ITS samples, so the weight
        must not read as good as a native full null. The cap sits above integrate's admission
        gate on purpose: rescued evidence is admissible, and flagged."""
        w = null_weight(int(n_ref_of[i]), args.null_full_n)
        return min(w, args.rescue_weight_cap) if null_source[i] != "own" else w

    with open(f"{args.out_prefix}_segments.bed", "w") as fo:
        for si, chrom, a, b, direction, peak, n in sorted(
            segments, key=lambda r: (samples[r[0]], r[1], r[2])
        ):
            fo.write(f"{chrom}\t{a}\t{b}\t{samples[si]}|{direction}|z={peak:.1f}|n={n}\t"
                     f"{min(int(abs(peak) * 100), 1000)}\t+\n")

    # ---- blocks/ tracks -------------------------------------------------------------------
    # The same segments again, in the SHARED blocks/*.bed schema (pf_cnv.blockbed) so covscan can
    # be intersected with the gcnv / naivecov / het / delly tracks without a per-file parser. Split
    # in two because they answer different questions: `_blocks.bed` is segments at the CATALOGUED
    # loci, `_discovery_blocks.bed` is everything else -- the de-novo material, which is where the
    # artifact blacklist and the carrier table apply.
    # read here rather than reusing `creg` (scoped to the track branch) or `creg_all`
    # (defined later, in the loci section) -- this writer must not depend on either.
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

    # Emitted in exactly the shape pf_cnv.delbreak --prep-manifest expects, so the label can be
    # produced automatically instead of supplied by hand ("swga_like" still matches the default
    # --swga-prep-pattern substring). An explicitly supplied manifest still wins downstream.
    with open(f"{args.out_prefix}_coverage_class.tsv", "w") as fo:
        fo.write("sample\tcoverage_class\n")
        for i, s in enumerate(samples):
            fo.write(f"{s}\t{covclass[i]}\n")

    # ---- per-locus scoring --------------------------------------------------------------
    # Keyed on CALL-REGION genes, not on the footprint file's target_gene. The two disagree:
    # breakpoints_tandem.onebased.tsv says "plasmepsin" where call_regions.onebased.tsv says plasmepsin2 and
    # plasmepsin3, so a downstream join on (sample, gene) silently dropped every plasmepsin row.
    # Attaching footprints to call regions by OVERLAP fixes that and is biologically right --
    # pm2/pm3 amplification is one tandem event spanning both genes, so both genes legitimately
    # carry the same evidence. It also means a call region with NO catalogued footprint (K13,
    # hrp2, hrp3) still gets a row and can still be served by the de-novo segment line.
    idx_of = {s: i for i, s in enumerate(samples)}
    known = read_footprints(args.footprints) if args.footprints else []
    creg_all = read_call_regions(args.call_regions) if args.call_regions else []
    if args.extra_regions:
        xreg, xfp = read_extra_regions(args.extra_regions)
        # appended, never merged into the catalogued lists: these rows must reach the per-locus
        # scorer and nothing else. Discovery's novelty/blacklist logic reads `known` too, which is
        # correct -- an add-on locus IS a known span, so a candidate landing on it is not novel.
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
                  # no catalogued footprint here (K13, hrp2, hrp3): still emit the row so the
                  # de-novo segment line and the QC tiers reach downstream.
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
                # A rescued group is scored BOTH ways and reports both. Recentring the borrowed
                # null on the recipient was tried and does not help (own-reference median and
                # group median both made a small group worse), and neither null dominates
                # everywhere -- so the honest output is the pair, with the rescued one driving
                # the call and z_own kept beside it for anyone checking what borrowing changed.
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
        # One row per (sample, gene): that sample's BEST-scoring catalogued footprint. Chosen per
        # sample, not per cohort, because a locus can carry several distinct breakpoints within one
        # cohort (MDR1 and plasmepsin routinely do; CRT is the homogeneous exception) -- so the
        # winning span has to be a per-sample question, mirroring how amplicon.py ranks candidates.
        # DIRECTION-AWARE. Ranking on |z| alone lets a strong DEPLETION win at a duplication locus
        # (and vice versa), which then becomes the row the truth table reads -- a footprint pointing
        # the wrong way is not "the best evidence for this call", it is evidence against it.
        # Preference is lexicographic: a footprint pointing the RIGHT way always beats one pointing
        # the wrong way, and |z| only breaks ties within a direction. The fallback is deliberate --
        # when every footprint points the wrong way the strongest is still reported (so the row
        # shows covscan disagreeing) rather than the sample silently losing its covscan line.
        # Direction from the house convention shared with genotype/integrate/hetblock/delbreak.
        # Per-sample footprint selection. See footprint_pref() for why this ranks on FIT
        # (copy-estimate deviation) rather than |z| -- z grows with span length, so it used to hand
        # the row to the widest, most-diluted footprint and true carriers came out `ambiguous`.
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
        # Pre-selection rows, so a different selection rule can be scored offline instead of by
        # re-running the whole scan (one 2,200-sample pass per candidate margin otherwise).
        if getattr(args, "emit_footprints", False):
            with gzip.open(f"{args.out_prefix}_footprints.tsv.gz", "wt") as fo:
                fo.write("sample\tcohort\tgene\tfootprint_id\tn_windows\tz\tcn_est\n")
                for r_ in rows:
                    if not r_[3]:
                        continue
                    fo.write(f"{r_[0]}\t{r_[1]}\t{r_[2]}\t{r_[3]}\t{r_[7]}\t"
                             f"{r_[8]:.4f}\t{r_[10]:.4f}\n")
        # dup_sep per footprint, and from it the threshold this locus can actually support.
        # A fixed z does not transfer: z=6 gave PPV 93% on the clean global cohort and 67% on
        # noisy Uganda, because separation differs. dup_l2r is EXPLICIT rather than assumed --
        # hardcoding a 2-copy change is what made my dup_sep 5x wrong on MDR1, where the real
        # amplifications sit near 3 copies.
        # dup_sep = expected duplication signal / null spread, both in log2 units. dup_l2r is an
        # EXPLICIT parameter, not an assumption baked in: hardcoding a 1->2 copy change (0.9) is
        # what made my dup_sep 5x wrong on MDR1, whose amplifications commonly sit near 3 copies.
        sep_of, zcall_of = {}, {}
        for fid in {r_[3] for r_ in rows}:
            zs_ = np.array([r_[8] for r_ in rows if r_[3] == fid], dtype=float)
            sds = [r_[9] for r_ in rows if r_[3] == fid and np.isfinite(r_[9])]
            raw = float(np.median(sds)) if sds else float("nan")
            # Per-locus dup_l2r when call_regions.onebased.tsv supplies one, else the global default.
            # NOTE this is INERT on a cohort with a tight null: dup_sep there runs 13-41 while
            # z_for_locus only deviates from z_call below z_call + min_headroom (5.5), so the
            # threshold stays 4.0 whatever dup_l2r says. It bites only where separation is already
            # marginal -- the noisy sWGA cohort, whose dup_sep is 5.8-9.8.
            gene_of_fp = next((r_[2] for r_ in rows if r_[3] == fid), None)
            dl2r = dup_l2r_of.get(gene_of_fp, args.dup_l2r)
            theo = dl2r / raw if raw and np.isfinite(raw) and raw > 0 else float("inf")
            # EMPIRICAL dup level: where the elevated samples actually sit, not where a clean
            # 1->2 copy change says they should. The theoretical level (dup_l2r / null spread)
            # reaches 17-42 on a cohort with a tight null, while real carriers sit at z 6-10 --
            # attenuated by subclonality, mixed infection and a footprint wider than the event --
            # so the two-sided rule filed 127-160 true carriers as ambiguous. Needs enough
            # elevated samples to mean anything; below that, fall back to the theoretical level.
            hi = zs_[np.isfinite(zs_) & (zs_ >= args.z_call)]
            emp = float(np.median(hi)) if len(hi) >= args.dup_level_min_n else float("nan")
            ds = emp if (args.empirical_dup_level and np.isfinite(emp)) else theo
            sep_of[fid] = ds
            zcall_of[fid] = z_for_locus(ds, args.z_call, args.min_headroom)
            # Report where the carriers actually sit in COPIES. --dup-l2r is a claim about event
            # size, and until now nothing checked it: a locus whose carriers estimate at 3 copies
            # while dup_l2r says 1.0 is a mis-specified threshold announcing itself. Diagnostic
            # only -- it does not feed the call, since the estimate is itself attenuated.
            cns = [r_[10] for r_ in rows
                   if r_[3] == fid and np.isfinite(r_[8]) and r_[8] >= args.z_call]
            if len(cns) >= args.dup_level_min_n:
                mcn = float(np.median(cns))
                flag = "" if abs(np.log2(max(mcn, 1e-6) / args.ploidy) - args.dup_l2r) < 0.5 \
                    else f"  <-- --dup-l2r {args.dup_l2r} implies " \
                         f"{args.ploidy * 2 ** args.dup_l2r:.1f} copies"
                print(f"covscan: {fid}: {len(cns)} elevated samples, median cn_est "
                      f"{mcn:.2f}{flag}", file=sys.stderr)
        # ---- de-novo SEGMENT line -------------------------------------------------------
        # The model-free analogue of gcnv_hmm_segment, independent of any catalogued breakpoint:
        # did an unsupervised run clear threshold inside this call region? Weaker than the
        # footprint aggregate on the control cohort (MDR1 92%/4.0%/PPV 77 vs 96%/0.5%/PPV 96),
        # which is the same relationship gcnv_hmm_segment has to dcr_amplicon_elevation -- it is
        # a second, differently-wrong witness, not a replacement. Taken from the FINE pass, whose
        # resolution is chosen for exactly this question; falls back to the coarse pass if the
        # fine pass did not run.
        seg_src = fine_segments if fine_segments else segments
        # Overlap the GENE, not the call window. The call windows are breakpoint-union spans and
        # some are enormous -- K13's is 500 kb around a 2.2 kb gene -- so "a segment overlaps the
        # call region" meant "a CNV anywhere in half a megabase" and fired in 24.7% of samples.
        # This is the same lesson integrate already records for naivecov: covers_gene, not
        # in_call_region. A flank is allowed because a deletion's called bounds sit inside the
        # truth (a window straddling a breakpoint averages deleted with intact sequence).
        seg_hit = {}
        bridges = []
        tol = args.segment_gene_tol
        group_of = {int(i): g for g, (gi, _c, _z, _r) in group_state.items() for i in gi}
        for si, chrom, s0, e0, direction, peak, nseg in seg_src:
            for gene, c_, a_, b_, gs_, ge_ in creg_all:
                if c_ != chrom:
                    continue
                # ASYMMETRIC, because the biology is asymmetric. A duplication only duplicates the
                # gene if it spans the WHOLE gene; a deletion disrupts it by removing ANY part. A
                # symmetric "overlaps the region" rule is what let 80 of 96 hrp2 false positives in
                # -- real deletions starting ~2 kb DISTAL to hrp2, never touching the gene at all.
                # `tol` absorbs breakpoint attenuation only: a window straddling a breakpoint
                # averages event with non-event sequence, so a called bound sits up to about half a
                # window inside the truth.
                if direction == "dup":
                    if s0 > gs_ + tol or e0 < ge_ - tol:
                        continue
                else:
                    # The del tolerance is DIRECTIONAL, and the hrp loci show why the two sides
                    # mean different things. A segment that stops just short of the gene coming
                    # FROM THE INTERIOR is evidence the gene is deleted: at a subtelomeric locus
                    # the remaining distance is unmeasurable (core ends 3 kb past hrp3) and the
                    # deletion runs to the telomere. Eight true hrp3 deletions carrying z of -6.8
                    # to -32.3 died 802-3802 bp short of the gene for exactly this reason.
                    # A segment sitting BEYOND the gene, running away toward the telomere, is not
                    # evidence at all -- a deletion that starts after the gene leaves the gene
                    # intact, which is what 80 of 96 hrp2 false positives were.
                    # The reach is SUBTELOMERIC-ONLY. Its whole justification is that the
                    # remaining distance is unmeasurable because the deletion runs to the telomere
                    # -- which says nothing about a gene in the middle of a chromosome. Applied
                    # uniformly it fired on K13, 1,198 kb from the nearer contig end, for a segment
                    # that died 5 kb short of the gene.
                    #
                    # Gated on DISTANCE TO THE CONTIG END, not on the region-class file, and that
                    # is deliberate: every call region including hrp2 and hrp3 is classified
                    # `Core` there, because the chr13 Core boundary was hand-extended precisely to
                    # bring hrp3 in. Gating on the class would have stripped the reach from the two
                    # loci it exists for. Measured distances: hrp3 84 kb, hrp2 98 kb, then a wide
                    # gap to plasmepsin2 293 kb, MDR1 381, CRT 403, GCH1 974, K13 1,198.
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
                    # ...and the reach is only honoured when the RUNWAY IT CROSSES gives no
                    # evidence against it. Extending to the gene assumes the deletion continues;
                    # if the intervening sequence is measurable and INTACT, the deletion demonstrably
                    # stopped and the assumption is refuted. That distinction is the whole
                    # difference between the two loci: over the gap-plus-gene the eight recovered
                    # hrp3 deletions sit at z -23.6 to -3.6 while the eight hrp2 false positives
                    # sit at -2.8 to -0.2. (Scoring the GENE BODY alone does not work -- it is only
                    # three windows at both loci, so it is noisy and attenuated: real hrp3
                    # deletions score a median of just -1.5 there.)
                    if e0 <= gs_ or s0 >= ge_:
                        # PRIMARY test: is the gene body itself at deletion-level depth? Direct,
                        # needs no null, and unlike the runway aggregate it cannot be diluted by
                        # intact flanking sequence -- see gene_depleted_fraction.
                        if args.segment_del_min_windows > 0:
                            gcols = [j for (ws_, we_, j) in by.get(chrom, [])
                                     if we_ > gs_ and ws_ < ge_]
                            n_dep, _mn = gene_depleted_windows(lr[si], gcols,
                                                               args.segment_del_depth_frac)
                            if n_dep < args.segment_del_min_windows:
                                continue
                        else:
                            # fallback: the runway z-test (blunter -- see --segment-del-gap-z)
                            br = (e0, ge_) if e0 <= gs_ else (gs_, s0)
                            bridges.append((si, gene, chrom, br[0], br[1],
                                            direction, peak, s0, e0))
                            continue
                key = (samples[si], gene)
                prev = seg_hit.get(key)
                if prev is None or abs(peak) > abs(prev[1]):
                    seg_hit[key] = (direction, peak, s0, e0)

        # Resolve the short-stopping deletions: admit one only if the runway it would have to
        # cross is itself depleted (or unmeasurable). Batched by distinct interval -- segment
        # bounds land on window edges, so within `--segment-del-reach` there are only a handful.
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
                zc = zcall_of.get(fid, args.z_call)
                z = r_[8]
                si_ = idx_of[s]
                sh = seg_hit.get((s, gene))
                sc = sh[0] if sh else "none"
                sz = f"{sh[1]:.2f}" if sh else ""
                ss = str(sh[2]) if sh else ""
                se = str(sh[3]) if sh else ""
                zo = r_[11]
                # coverage_class travels WITH the locus rows so integrate can reason about
                # sample quality without a second file and a second process input. It is the same
                # label written to _coverage_class.tsv, just carried where it is consumed.
                qcols = (f"{sample_qc[si_]}\t{null_quality[si_]}\t{_weight(si_)}\t"
                         f"{n_ref_of[si_]}\t{null_source[si_]}\t"
                         f"{'' if not np.isfinite(zo) else format(zo, '.2f')}\t{covclass[si_]}")
                if not np.isfinite(z):
                    # Call region with no catalogued footprint (K13, hrp2, hrp3): the footprint
                    # line abstains -- "no_footprint", which is NOT "no_call" -- and the row
                    # exists so the de-novo segment line and the QC tiers still reach downstream.
                    fo.write(f"{s}\t{r_[1]}\t{gene}\t\t{r_[4]}\t{r_[5]}\t{r_[6]}\t0"
                             f"\t\t\t\t\tno_footprint\t{sc}\t{sz}\t{ss}\t{se}\t{qcols}\n")
                    continue
                # two-sided: a confident negative must ALSO sit below the two-copy level, or the
                # sample is ambiguous. Taking the first matching branch instead silently resolves
                # every overlap toward "duplication".
                z_dup = z - sep_of.get(fid, args.z_call)
                if z >= zc and z_dup > -args.z_below_dup:
                    call = "dup"
                elif z <= -zc and (-z) - sep_of.get(fid, args.z_call) > -args.z_below_dup:
                    call = "del"
                elif abs(z) < zc and (abs(z) - sep_of.get(fid, args.z_call)) <= -args.z_below_dup:
                    call = "no_call"
                else:
                    call = "ambiguous"
                fo.write(f"{s}\t{r_[1]}\t{gene}\t{fid}\t{r_[4]}\t{r_[5]}\t{r_[6]}\t"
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
            """Median z of the NARROW candidate's carriers over the sequence the WIDE candidate
            adds. Scored on the same samples so the comparison is like-for-like."""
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
                # WHICH samples carry it, not just how many -- a discovery report is only
                # actionable if you can go and look at the carriers.
                cidx = np.where(ok & (signed >= args.z_call))[0]
                carriers = ";".join(samples[i] for i in cidx)
                mem = [s for s in src
                       if s[1] == chrom and s[4] == direction and s[3] > a and s[2] < b]
                conc, smad, emad = bound_concordance(mem, a, b)
                if args.discover_min_concordance and np.isfinite(conc) \
                        and conc < args.discover_min_concordance:
                    continue
                # Per-carrier strength, long-format. Discovery's carrier list is ~60-70% precise
                # and the two groups are NOT interleaved: on the control cohort the carrier z
                # separates true from false at AUC 0.79 (MDR1) and 0.92 (plasmepsin2). Emitting
                # the number per carrier lets a caller cut the list without re-running the scan,
                # and keeps that decision OUT of discovery, whose thresholds decide which LOCI are
                # found -- a different question with a different optimum.
                det = [(samples[i], samp_group.get(samples[i], ""),
                        float(signed[i]), float(l2s[i]))
                       for i in cidx]
                czs = [d_[2] for d_ in det]
                crs = [2.0 ** d_[3] for d_ in det if np.isfinite(d_[3])]
                npar = sum(1 for s_, e_ in paralogs.get(chrom, []) if e_ > a and s_ < b)
                # Known-artifact overlap. Unlike n_paralog_genes -- a per-run HINT, since a real
                # event can sit beside a paralog -- this names a locus already shown to be a
                # reference-mapping artifact by recurring across independent cohorts at the same
                # carrier fraction. Populations differ; a real segregating polymorphism does not
                # hold its frequency across a Ugandan sWGA cohort and a Cambodia-heavy one.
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
        # rank by separation, but a candidate carried by a large share of the cohort is far more
        # likely a mapping artifact or a region the null describes badly than a real segregating
        # event -- on Uganda the top novel candidates carried 41-111 of 374 samples while CRT
        # carried 33. carrier_fraction RANKS rather than filters: a genuinely common deletion
        # polymorphism would be penalised by a hard cut, so it is a prior, not a verdict.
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
        # DROP blacklisted candidates by default. This is the one place covscan removes rather
        # than annotates, and it is justified by the evidence being about the LOCUS, not the
        # sample: these regions were shown to be reference-mapping artifacts by holding their
        # carrier fraction across independent cohorts and populations. Keep them with
        # --keep-blacklisted when auditing the blacklist itself; the reason is always reported.
        if blacklist and not args.keep_blacklisted:
            # `bl` is the LAST field of the candidate row (see the row tuple above) and the last
            # column of the header. Indexing it positionally as [22] instead selected
            # n_paralog_genes and silently turned this into a PARALOG filter -- dropping 20 of 40
            # candidates including chr1 dups that are on no blacklist. Paralog overlap is a hint,
            # never a filter: a real event can sit beside a paralog. Keep this reading the tail.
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
                     # gene_body = genes this candidate ACTUALLY overlaps. footprint_* = the
                     # catalogued span it captures, which can sit tens of kb from its own gene.
                     # Reporting them in one column is what produced "MDR1" labels 85 kb from MDR1.
                     "\tstart_mad\tend_mad\tnovelty\tgene_body"
                     "\tfootprint_id\tfootprint_gene\tfootprint_captured\tn_windows"
                     "\tcarriers\tscale_tiles\tcarrier_z_median\tcarrier_cr_median"
                     "\tn_paralog_genes\tartifact_blacklist\n")
            for d in disc:
                fo.write("\t".join(f"{x:.2f}" if isinstance(x, float) else str(x)
                                    for x in d) + "\n")
        # One row per (candidate, carrier) -- a table to post-process, rather than these numbers
        # crammed into the candidate row. Join back on candidate_id.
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
