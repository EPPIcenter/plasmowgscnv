"""covscan core logic.

The two properties worth pinning are the ones that were wrong first time round: runs are measured
in genomic SPAN (step-1 sliding windows are near-perfectly correlated, so a run of N windows is
nearly free -- that produced 102k segments on 374 samples), and subtelomeric integrity takes the
MEDIAN across contigs so a real one-contig event does not look like a degraded library.
"""

import numpy as np
import pytest

from pf_cnv import covscan
from pf_cnv.covscan import call_runs, sliding_mean, subtelomeric_integrity


def _positions(n, size=500):
    return np.arange(n) * size, np.arange(n) * size + size


def test_call_runs_requires_genomic_span_not_window_count():
    z = np.zeros(40)
    z[10:18] = 6.0                      # 8 consecutive windows = 4 kb of span
    w_start, w_end = _positions(40)
    short = list(call_runs(z, 4.0, w_start, w_end, min_span=20000))
    assert short == [], "4 kb of supra-threshold span must not satisfy a 20 kb minimum"
    long_enough = list(call_runs(z, 4.0, w_start, w_end, min_span=3000))
    assert len(long_enough) == 1
    i, j, direction, peak = long_enough[0]
    assert (i, j, direction) == (10, 17, "dup") and peak == 6.0


def test_call_runs_is_two_sided():
    z = np.zeros(60)
    z[5:40] = -7.5
    w_start, w_end = _positions(60)
    runs = list(call_runs(z, 4.0, w_start, w_end, min_span=5000))
    assert [r[2] for r in runs] == ["del"]
    assert runs[0][3] == -7.5


def test_sliding_mean_matches_a_naive_window_mean():
    x = np.arange(24, dtype=float).reshape(2, 12)
    got = sliding_mean(x, 4)
    assert got.shape == (2, 9)
    for r in range(2):
        for k in range(9):
            assert np.isclose(got[r, k], x[r, k:k + 4].mean())


def test_subtelomeric_integrity_medians_across_contigs():
    """One collapsed contig end is a real event; all of them is a degraded library."""
    windows, cols = [], 0
    for c in range(4):
        for w in range(10):
            windows.append((f"chr{c}", w * 500, w * 500 + 500))
            cols += 1
    lr = np.zeros((2, cols))
    # sample 0: only chr0's terminus collapses (a real subtelomeric deletion)
    lr[0, 7:10] = -8.0
    # sample 1: every contig's terminus collapses (a degraded library)
    for c in range(4):
        lr[1, c * 10 + 7:c * 10 + 10] = -8.0
    base = np.zeros(2)
    got = subtelomeric_integrity(lr, windows, base, terminal_bp=1500)
    assert got[0] == 0.0, "a single affected contig must not move the median"
    assert got[1] == -8.0, "all contigs affected must move it"


# --- GC correction -----------------------------------------------------------------------

def test_gc_correct_removes_a_per_sample_gc_trend():
    """Two samples with OPPOSITE GC slopes: the shared baseline cannot fix this, gc_correct can."""
    rng = np.random.default_rng(0)
    gc = np.linspace(0.10, 0.40, 4000)
    lr = np.vstack([2.0 * (gc - 0.25), -2.0 * (gc - 0.25), np.zeros_like(gc)])
    lr = lr + rng.normal(0, 0.01, lr.shape)
    before = np.abs([np.corrcoef(row, gc)[0, 1] for row in lr])
    out = covscan.gc_correct(lr, gc, n_bin=20, min_bin=10)
    after = np.abs([np.corrcoef(row, gc)[0, 1] for row in out])
    assert before[0] > 0.9 and before[1] > 0.9
    assert after[0] < 0.2 and after[1] < 0.2
    # the flat sample is left alone
    assert np.allclose(out[2], lr[2], atol=0.05)


def test_gc_correct_preserves_sample_level():
    """Only the GC SHAPE comes off -- a sample's overall level must survive."""
    gc = np.linspace(0.1, 0.4, 2000)
    lr = np.vstack([gc - 0.25 + 3.0, np.zeros_like(gc)])
    out = covscan.gc_correct(lr, gc, n_bin=10, min_bin=10)
    assert abs(np.median(out[0]) - np.median(lr[0])) < 1e-6


def test_gc_correct_fit_cols_protects_the_signal_it_is_fitted_around():
    """A duplication that dominates its own GC bin must not set the median subtracted from it."""
    gc = np.concatenate([np.full(500, 0.15), np.full(500, 0.35)])
    ctrl = list(range(0, 500)) + list(range(500, 600))   # only 500-599 of the high-GC bin
    lr = np.zeros((6, 1000))
    lr[:3, 600:] = 1.0                                   # the event fills most of the high-GC bin
    fit_all = covscan.gc_correct(lr, gc, n_bin=2, min_bin=50)
    fit_ctl = covscan.gc_correct(lr, gc, n_bin=2, min_bin=50, fit_cols=ctrl)
    # fit-all takes the bin median FROM the carriers and subtracts their own signal away
    assert fit_all[:3, 600:].mean() < 0.5
    assert fit_ctl[:3, 600:].mean() > 0.9
    assert fit_ctl[3:, 600:].mean() == pytest.approx(0.0, abs=1e-6)


def test_gc_correct_no_ops_without_enough_windows():
    gc = np.linspace(0.1, 0.4, 50)
    lr = np.random.default_rng(1).normal(0, 1, (3, 50))
    assert np.array_equal(covscan.gc_correct(lr, gc, n_bin=20, min_bin=50), lr)


def test_gc_correct_tolerates_windows_with_no_gc():
    gc = np.linspace(0.1, 0.4, 1000)
    gc[::10] = np.nan
    lr = np.tile(2.0 * np.nan_to_num(gc - 0.25), (3, 1))
    out = covscan.gc_correct(lr, gc, n_bin=10, min_bin=10)
    assert np.isfinite(out).all()


# --- copy number -------------------------------------------------------------------------

def test_copy_number_is_two_to_the_log2_ratio():
    assert covscan.copy_number(0.0) == pytest.approx(1.0)
    assert covscan.copy_number(1.0) == pytest.approx(2.0)
    assert covscan.copy_number(np.log2(3.0)) == pytest.approx(3.0)
    assert covscan.copy_number(-1.0) == pytest.approx(0.5)


def test_copy_number_honours_ploidy_and_clips():
    assert covscan.copy_number(1.0, ploidy=2) == pytest.approx(4.0)
    assert covscan.copy_number(50.0, cn_max=20.0) == pytest.approx(20.0)


# --- bounded separation score ------------------------------------------------------------

def test_separation_score_is_bounded_when_the_background_collapses():
    """A degenerate background must not produce an unbounded score.

    Before the floor, a candidate whose non-carriers were near-identical divided by a ~1e-6 MAD
    and scored 110+, outranking CRT's 9.35 -- the ranking was sorting on how degenerate the
    background happened to be, not on how cleanly the candidate separated.
    """
    z = np.concatenate([np.full(90, 0.0), np.full(10, 8.0)])
    sep, ncar = covscan.separation_score(z, 4.0)
    assert ncar == 10
    assert sep == pytest.approx(8.0)   # the z gap itself, not a blown-up denominator

    # a genuinely well-separated candidate with a normal background still outscores a weak one
    rng = np.random.default_rng(2)
    strong = np.concatenate([rng.normal(0, 1, 90), rng.normal(9, 1, 10)])
    weak = np.concatenate([rng.normal(0, 1, 90), rng.normal(4.5, 1, 10)])
    assert covscan.separation_score(strong, 4.0)[0] > covscan.separation_score(weak, 4.0)[0]


# --- discovery QC ------------------------------------------------------------------------

def _seg(si, chrom, a, b, direction="dup"):
    return (si, chrom, a, b, direction, 5.0, 10)


def test_bound_concordance_separates_an_anchored_event_from_a_smear():
    anchored = [_seg(i, "c1", 1000 + 200 * (i % 2), 21000 - 200 * (i % 2)) for i in range(8)]
    smear = [_seg(i, "c1", 1000 + 3000 * i, 21000 + 2500 * i) for i in range(8)]
    ca, sa, ea = covscan.bound_concordance(anchored, 1000, 21000)
    cs, ss, es = covscan.bound_concordance(smear, 1000, 21000)
    assert ca > 0.9 and cs < 0.6
    assert sa < ss and ea < es


def test_bound_concordance_needs_two_members():
    c, s, e = covscan.bound_concordance([_seg(0, "c1", 0, 100)], 0, 100)
    assert np.isnan(c) and np.isnan(s) and np.isnan(e)


def test_dedupe_candidates_keeps_the_first_of_an_overlapping_run():
    # rank order in, as dedupe_candidates documents
    cands = [("c1", 1000, 21000, "dup"), ("c1", 3000, 23000, "dup"),
             ("c1", 90000, 110000, "dup"), ("c1", 1000, 21000, "del")]
    kept = covscan.dedupe_candidates(cands, lambda c: c[0], lambda c: c[1],
                                     lambda c: c[2], lambda c: c[3], 0.5)
    assert [c[1] for c in kept] == [1000, 90000, 1000]
    # the del at the same span survives -- direction is part of the key
    assert kept[-1][3] == "del"


def test_dedupe_candidates_disabled_at_zero_overlap_requirement():
    cands = [("c1", 0, 100, "dup"), ("c1", 0, 100, "dup")]
    keep = covscan.dedupe_candidates(cands, lambda c: c[0], lambda c: c[1],
                                     lambda c: c[2], lambda c: c[3], 1.01)
    assert len(keep) == 2


def test_contiguous_blocks_splits_at_a_gap():
    wins = [("c1", 0, 500, 0), ("c1", 500, 1000, 1), ("c1", 14000, 14500, 2)]
    # window_index tuples are (start, end, col); contiguous_blocks reads [0]/[1]
    w = [(x[1], x[2], x[3]) for x in wins]
    assert [len(b) for b in covscan.contiguous_blocks(w, 1000)] == [2, 1]
    assert [len(b) for b in covscan.contiguous_blocks(w, 20000)] == [3]


def test_scan_does_not_join_a_run_across_an_excluded_region():
    """Two flanking signals bracketing a gap must not become one segment spanning it.

    This is how a var-flank artifact became a 30 kb Uganda "deletion" whose middle third was
    never measured -- and how min_span got satisfied by bracketing a gap instead of by evidence.
    """
    rng = np.random.default_rng(3)
    # 40 windows left of a 14 kb hole, 40 right; sample 0 depleted on BOTH flanks only
    left = [("c1", 500 * i, 500 * i + 500, i) for i in range(40)]
    right = [("c1", 34000 + 500 * i, 34500 + 500 * i, 40 + i) for i in range(40)]
    windows = [(w[0], w[1], w[2]) for w in left + right]
    lr = rng.normal(0, 0.02, (30, 80))
    lr[0, 30:40] -= 3.0
    lr[0, 40:50] -= 3.0
    base = np.zeros(30)
    ref = np.ones(30, dtype=bool); ref[0] = False
    disp = np.full(30, 0.1)
    joined, _ = covscan.scan(lr, windows, base, ref, disp, 4, 4.0, 5000, max_gap=50000)
    split, _ = covscan.scan(lr, windows, base, ref, disp, 4, 4.0, 5000, max_gap=1000)
    # with a permissive gap the run spans the hole; with the default it cannot
    assert any(s[3] - s[2] > 20000 for s in joined)
    assert all(s[3] - s[2] < 20000 for s in split)


def test_median_callability_keeps_a_window_a_real_deletion_makes_look_uncallable(tmp_path):
    """The fraction rule selects on outcome; the median rule does not.

    A window where 20% of the cohort carries a deletion reads as 80% callable and is dropped by
    min_callable_frac=0.9 -- which is how every chr13 window past 2.807 Mb vanished on the hrp
    cohort, leaving hrp3 with no windows and covscan reporting `none` for all 1,617 samples.
    """
    import gzip
    from pf_cnv.cluster import build_matrix
    n, w = 20, 4
    for i in range(n):
        with gzip.open(tmp_path / f"S{i:02d}.regions.bed.gz", "wt") as fh:
            for j in range(w):
                # window 2 is deleted in the first 4 samples (20% carriers), fine in the rest;
                # window 3 is genuinely unmappable in everyone
                if j == 2:
                    d = 0.0 if i < 4 else 50.0
                elif j == 3:
                    d = 0.0
                else:
                    d = 50.0
                fh.write(f"c1\t{j*500}\t{j*500+500}\t{d}\n")
    files = [str(p) for p in sorted(tmp_path.glob("*.regions.bed.gz"))]

    _, wins_frac, _ = build_matrix(files, 0.9, 1.0, use_median=False)
    _, wins_med, _ = build_matrix(files, 0.9, 1.0, use_median=True)
    starts_frac = {w_[1] for w_ in wins_frac}
    starts_med = {w_[1] for w_ in wins_med}
    assert 1000 not in starts_frac      # the deletion polymorphism is dropped...
    assert 1000 in starts_med           # ...but survives the median rule
    assert 1500 not in starts_frac      # the truly unmappable window is dropped by BOTH
    assert 1500 not in starts_med


def test_segment_gene_match_is_asymmetric():
    """A dup must span the WHOLE gene; a del need only touch part of it. That is the biology, and
    a symmetric rule let 80 of 96 hrp2 false positives in -- real deletions starting distal to the
    gene, never overlapping it."""
    GS, GE, tol = 1000, 2000, 500

    def matches(direction, s0, e0):
        if direction == "dup":
            return not (s0 > GS + tol or e0 < GE - tol)
        return not (e0 <= GS - tol or s0 >= GE + tol)

    # spans the whole gene -> both directions accept
    assert matches("dup", 500, 2500) and matches("del", 500, 2500)
    # starts inside the gene -> a dup does NOT duplicate it, a del still disrupts it
    assert not matches("dup", 1600, 3000)
    assert matches("del", 1600, 3000)
    # entirely distal, the hrp2 false-positive shape -> neither
    assert not matches("dup", 2600, 4000)
    assert not matches("del", 2600, 4000)
    # just distal but inside the attenuation tolerance -> del accepts, dup still needs the span
    assert matches("del", 1900, 3000)
    assert not matches("dup", 1900, 3000)


def test_deletion_reach_is_directional():
    """Same gap, opposite meaning, decided by which side runs out of measurable sequence.

    A segment dying short of a subtelomeric gene FROM THE INTERIOR is evidence the gene is deleted;
    one sitting beyond it, running toward the telomere, is not -- a deletion starting past the gene
    leaves the gene intact, which is what most hrp2 false positives were.
    """
    GS, GE, tol, reach = 2840727, 2841703, 500, 5000
    contig_end = 2844785                       # telomere side is distal (higher coords)

    def matches(s0, e0):
        if GS <= contig_end - GE:
            lo, hi = GS - tol, GE + reach
        else:
            lo, hi = GS - reach, GE + tol
        return not (e0 <= lo or s0 >= hi)

    # stops 802 bp short coming from the interior -> counts (the real hrp3 case)
    assert matches(2832425, 2839925)
    # stops 3802 bp short -> still counts, inside the reach
    assert matches(2823425, 2836925)
    # dies well short, beyond the reach -> does not
    assert not matches(2800000, 2830000)
    # sits past the gene running to the telomere -> does NOT count (the hrp2 FP shape)
    assert not matches(2842400, 2844785)


def test_short_stopping_deletion_needs_a_depleted_runway():
    """The reach is an assumption; the runway test is what makes it refutable.

    A deletion segment dying short of the gene is only extended to it if the sequence in between
    is itself depleted. Where that sequence is measurable and INTACT, the deletion demonstrably
    stopped -- which is what separates the recovered hrp3 deletions (runway z -23.6 to -3.6) from
    the hrp2 false positives (-2.8 to -0.2).
    """
    admit = lambda runway_z, thr=3.0: runway_z <= -thr
    assert admit(-23.57) and admit(-3.63)          # real hrp3 deletions continue through the gene
    assert not admit(-2.79) and not admit(-0.23)   # hrp2: the deletion really stopped
    # The margin is THIN -- 0.8 z between the worst true positive and the best false positive on
    # 16 samples -- so 3.0 is the only value in that range which separates them, and it is
    # calibrated on one benchmark rather than derived. Lowering it admits the hrp2 case.
    assert admit(-2.79, thr=2.5)
    assert not admit(-2.79, thr=3.0)


def test_read_call_regions_carries_gene_bounds():
    import io, textwrap
    from pathlib import Path
    import tempfile
    txt = ("gene\tgene_id\tchrom\tgene_start\tgene_end\tstrand\tcall_start\tcall_end\n"
           "K13\tPF3D7_1343700\tc13\t1724816\t1726997\t+\t1475906\t1975906\n")
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
        fh.write(txt)
        p = fh.name
    got = covscan.read_call_regions(p)
    assert got == [("K13", "c13", 1475906, 1975906, 1724816, 1726997)]
    # the call window is 500 kb around a 2.2 kb gene -- which is exactly why the segment line
    # must key on the gene body, not the window
    assert got[0][3] - got[0][2] == 500000
    assert got[0][5] - got[0][4] == 2181


def test_window_rows_step_emits_overlapping_windows():
    from pf_cnv.exclude import window_rows
    rows = [("c1", 0, 2000, "Core")]
    tiled = window_rows(rows, 500, 250)
    assert [(r[1], r[2]) for r in tiled] == [(0, 500), (500, 1000), (1000, 1500), (1500, 2000)]
    stepped = window_rows(rows, 500, 250, step=250)
    assert [(r[1], r[2]) for r in stepped][:4] == [(0, 500), (250, 750), (500, 1000), (750, 1250)]
    # every window is still full-width, and the interval is not overrun
    assert all(b - a == 500 or b == 2000 for a, b in [(r[1], r[2]) for r in stepped])
    assert max(r[2] for r in stepped) == 2000
    # a short trailing piece is still dropped by min_tile
    assert window_rows([("c1", 0, 600, "Core")], 500, 250, step=250) == [
        ("c1", 0, 500, "Core"), ("c1", 250, 600, "Core")]


def test_zero_depth_is_a_deletion_not_an_average():
    """A homozygous deletion must not be imputed to the column mean.

    `normalise` mapped depth <= 0 to NaN and then filled it with the COLUMN MEAN, so the strongest
    signal in the data came out reading as perfectly average -- verified on real hrp3-deleted
    samples, whose raw depth is 0.000 across the gene and which landed within 0.2 log2 of the mean.
    """
    from pf_cnv.cluster import normalise
    mat = np.full((5, 6), 50.0)
    mat[0, 2] = 0.0                      # one sample, one window, fully deleted
    imputed = normalise(mat.copy())
    floored = normalise(mat.copy(), min_ratio=0.05)
    col_mean = np.nanmean(imputed[1:, 2])
    assert abs(imputed[0, 2] - col_mean) < 1e-9      # the bug: indistinguishable from average
    assert floored[0, 2] == pytest.approx(np.log2(0.05))
    assert floored[0, 2] < -4                        # and now unmistakably a deletion
    # untouched samples are identical either way
    assert np.allclose(imputed[1:], floored[1:])


def test_a_degenerate_null_does_not_read_as_normal():
    """Where the reference samples are identical, mad is 0. NaN-ing that made z NaN and then 0 --
    'perfectly normal' -- so an extreme sample could never be called there."""
    rng = np.random.default_rng(7)
    n_win = 60
    windows = [("c1", 500 * i, 500 * i + 500, i) for i in range(n_win)]
    windows = [(w[0], w[1], w[2]) for w in windows]
    lr = rng.normal(0, 0.02, (12, n_win))
    lr[:, 20:32] = 0.0            # a stretch where EVERY sample is identical -> mad(ref) == 0
    lr[0, 20:32] = -5.0           # ...except sample 0, which is unmistakably deleted there
    ref = np.ones(12, dtype=bool); ref[0] = False
    segs, _ = covscan.scan(lr, windows, np.zeros(12), ref, np.full(12, 0.1),
                           4, 4.0, 3000)
    hit = [s for s in segs if s[0] == 0 and s[4] == "del"]
    assert hit, "an extreme sample in a zero-spread region must still be callable"


def test_zero_floor_leaves_non_zero_windows_untouched():
    """The floor censors zeros ONLY. A pseudocount perturbs every window instead, which is why the
    better-founded (depth+c)/(median+c) measured worse -- it pays a global cost for a local fix."""
    from pf_cnv.cluster import normalise
    mat = np.array([[40.0, 20.0, 0.0, 80.0, 40.0, 40.0]])
    floored = normalise(mat.copy(), min_ratio=0.05)
    pseudo = normalise(mat.copy(), pseudocount=1.0)
    # the floor changes the zero and nothing else
    assert floored[0, 1] == pytest.approx(np.log2(0.5))
    assert floored[0, 3] == pytest.approx(np.log2(2.0))
    assert floored[0, 2] == pytest.approx(np.log2(0.05))
    # the pseudocount shifts the untouched windows too, compressing the scale toward zero
    assert pseudo[0, 1] != pytest.approx(np.log2(0.5))
    assert abs(pseudo[0, 3]) < abs(floored[0, 3])
