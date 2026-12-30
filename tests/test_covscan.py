"""covscan core logic.

Two properties are easy to get wrong. Runs are measured in genomic span, because sliding windows with
step 1 are almost perfectly correlated and a run of N windows is weak evidence. Subtelomeric integrity
takes the median across contigs, so a real one-contig event does not look like a degraded library.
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
    """Two samples with opposite GC slopes: a shared baseline cannot fix this, gc_correct can."""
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
    """Only the trend against GC is removed; a sample's overall level is kept."""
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
    # fit-all takes the bin median from the carriers and subtracts their own signal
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

    Without a floor on the denominator, near-identical non-carriers give a tiny MAD, and candidates
    would rank on how collapsed their background is rather than on how cleanly they separate.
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
    """Two flanking signals bracketing a gap must not become one segment spanning it, or min_span
    could be met with no evidence for the sequence in between."""
    rng = np.random.default_rng(3)
    # 40 windows left of a 14 kb hole, 40 right; sample 0 depleted on both flanks only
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
    """The fraction rule drops a window that enough carriers have deleted; the median rule keeps it.

    A window deleted in 20% of the cohort is 80% callable, so min_callable_frac=0.9 drops it and the
    locus is left with no data.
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
    assert 1000 not in starts_frac      # the deletion polymorphism is dropped by the fraction rule
    assert 1000 in starts_med           # ...but survives the median rule
    assert 1500 not in starts_frac      # the truly unmappable window is dropped by both
    assert 1500 not in starts_med


def test_segment_gene_match_is_asymmetric():
    """A dup must span the whole gene; a del need only touch part of it. A symmetric rule would accept
    deletions that lie wholly beyond the gene."""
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
    # entirely distal to the gene -> neither
    assert not matches("dup", 2600, 4000)
    assert not matches("del", 2600, 4000)
    # just distal but inside the attenuation tolerance -> del accepts, dup still needs the span
    assert matches("del", 1900, 3000)
    assert not matches("dup", 1900, 3000)


def test_deletion_reach_is_directional():
    """The same gap means different things on the two sides of a subtelomeric gene.

    A segment that stops short of the gene from the interior may continue to the telomere. One lying
    beyond the gene leaves the gene intact.
    """
    GS, GE, tol, reach = 2840727, 2841703, 500, 5000
    contig_end = 2844785                       # telomere side is distal (higher coords)

    def matches(s0, e0):
        if GS <= contig_end - GE:
            lo, hi = GS - tol, GE + reach
        else:
            lo, hi = GS - reach, GE + tol
        return not (e0 <= lo or s0 >= hi)

    # stops 802 bp short coming from the interior -> counts
    assert matches(2832425, 2839925)
    # stops 3802 bp short -> still counts, inside the reach
    assert matches(2823425, 2836925)
    # dies well short, beyond the reach -> does not
    assert not matches(2800000, 2830000)
    # lies past the gene, running to the telomere -> does not count
    assert not matches(2842400, 2844785)


def test_short_stopping_deletion_needs_a_depleted_runway():
    """The runway test, used when the gene-depth test is disabled.

    A deletion segment that stops short of the gene is extended to it only if the sequence in between
    is itself depleted. Where that sequence is intact, the deletion stopped.
    """
    admit = lambda runway_z, thr=3.0: runway_z <= -thr
    assert admit(-23.57) and admit(-3.63)          # depleted runway: the deletion continues
    assert not admit(-2.79) and not admit(-0.23)   # intact runway: the deletion stopped
    # a lower threshold admits a weaker runway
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
    # the call window is 500 kb around a 2.2 kb gene, so the segment line must key on the gene body,
    # not the window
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
    """A complete deletion must not be imputed to the column mean.

    By default `normalise` turns zero depth into NaN and fills it with the column mean, so the deletion
    reads as average. `min_ratio` floors the ratio instead.
    """
    from pf_cnv.cluster import normalise
    mat = np.full((5, 6), 50.0)
    mat[0, 2] = 0.0                      # one sample, one window, fully deleted
    imputed = normalise(mat.copy())
    floored = normalise(mat.copy(), min_ratio=0.05)
    col_mean = np.nanmean(imputed[1:, 2])
    assert abs(imputed[0, 2] - col_mean) < 1e-9      # imputed: indistinguishable from average
    assert floored[0, 2] == pytest.approx(np.log2(0.05))
    assert floored[0, 2] < -4                        # floored: clearly a deletion
    # untouched samples are identical either way
    assert np.allclose(imputed[1:], floored[1:])


def test_a_degenerate_null_does_not_read_as_normal():
    """Where the reference samples are identical, their MAD is 0. That must not turn z into NaN and
    then 0, or an extreme sample could never be called there."""
    rng = np.random.default_rng(7)
    n_win = 60
    windows = [("c1", 500 * i, 500 * i + 500, i) for i in range(n_win)]
    windows = [(w[0], w[1], w[2]) for w in windows]
    lr = rng.normal(0, 0.02, (12, n_win))
    lr[:, 20:32] = 0.0            # a stretch where every sample is identical -> mad(ref) == 0
    lr[0, 20:32] = -5.0           # ...except sample 0, which is clearly deleted there
    ref = np.ones(12, dtype=bool); ref[0] = False
    segs, _ = covscan.scan(lr, windows, np.zeros(12), ref, np.full(12, 0.1),
                           4, 4.0, 3000)
    hit = [s for s in segs if s[0] == 0 and s[4] == "del"]
    assert hit, "an extreme sample in a zero-spread region must still be callable"


def test_zero_floor_leaves_non_zero_windows_untouched():
    """The floor changes only windows below it. A pseudocount shifts every window."""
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


def test_partial_gene_deletion_is_counted_not_averaged():
    """A deletion with a breakpoint inside the gene depletes only some of its windows.

    A "half the gene must be deleted" rule would reject one depleted window of three; counting windows
    admits it. A fraction would also change with the window step.
    """
    lo = np.log2(0.05)                       # a zero-depth window sits on the zero floor
    partial = np.array([np.log2(0.91), np.log2(0.23), lo])
    intact = np.array([np.log2(0.91), np.log2(1.75), np.log2(1.05)])
    cols = [0, 1, 2]

    n_partial, min_partial = covscan.gene_depleted_windows(partial, cols, 0.10)
    n_intact, min_intact = covscan.gene_depleted_windows(intact, cols, 0.10)

    assert n_partial >= 1                    # admitted by the default --segment-del-min-windows
    assert n_partial / len(cols) < 0.5       # a 0.5 fraction rule would reject it
    assert min_partial <= 0.10
    assert n_intact == 0 and min_intact > 0.5

    # a whole-gene deletion depletes every window
    whole = np.full(3, lo)
    assert covscan.gene_depleted_windows(whole, cols, 0.10)[0] == 3


def test_gene_depletion_rejects_a_segment_beside_an_intact_gene():
    """Reduced depth over the gene that never comes near zero is not a deletion."""
    for depths in ([0.706, 0.401, 0.302], [0.85, 0.834, 0.657], [1.277, 1.559, 0.737],
                   [1.531, 1.851, 0.391], [1.504, 1.95, 0.751], [1.352, 1.731, 0.779]):
        lr = np.log2(np.array(depths))
        n, mn = covscan.gene_depleted_windows(lr, [0, 1, 2], 0.10)
        assert n == 0, f"{depths} should not look deleted"
        assert mn > 0.10


def test_gene_depletion_handles_an_empty_window_set():
    n, mn = covscan.gene_depleted_windows(np.array([1.0]), [], 0.10)
    assert n == 0 and np.isnan(mn)


def test_overlapping_windows_rescale_tiles_to_hold_the_genomic_span():
    """A sliding window of N tiles spans N*step + (window - step) bp, so overlap shrinks the span of
    every --tiles setting unless it is rescaled."""
    def span(tiles, window, step):
        return tiles * step + (window - step)

    # flat: 20 tiles of 500 bp = 10 kb
    assert span(20, 500, 500) == 10000
    # the same setting at a 250 bp step covers only ~5 kb
    assert span(20, 500, 250) == 5250
    # doubling the tiles restores it
    assert span(40, 500, 250) == 10250
    # which is what the rescale factor produces
    factor = 500 / 250
    assert int(round(20 * factor)) == 40
    assert int(round(8 * factor)) == 16      # fine pass
    assert int(round(15 * factor)) == 30     # discovery pass


def test_overlap_stride_must_be_per_block_not_global():
    """Global index striding takes the wrong windows, because every core block restarts its tiling.

    A block holding an odd number of overlapping windows puts the next block out of phase.
    """
    # block A has an odd window count, so global parity flips for block B
    blkA = [(0 + 250 * i, 500 + 250 * i, i) for i in range(5)]        # starts 0,250,500,750,1000
    off = 100000
    blkB = [(off + 250 * i, off + 500 + 250 * i, 5 + i) for i in range(4)]
    wins = blkA + blkB

    glob = [w for k, w in enumerate(wins) if k % 2 == 0]
    per_block = ([w for k, w in enumerate(blkA) if k % 2 == 0]
                 + [w for k, w in enumerate(blkB) if k % 2 == 0])

    # per-block striding keeps every block in phase: starts are multiples of 500 from block start
    assert all((s - blkA[0][0]) % 500 == 0 for s, _e, _c in per_block[:3])
    assert all((s - blkB[0][0]) % 500 == 0 for s, _e, _c in per_block[3:])
    # global striding puts block B a step out of phase
    bglob = [w for w in glob if w[0] >= off]
    assert any((s - blkB[0][0]) % 500 != 0 for s, _e, _c in bglob)
    assert glob != per_block


def test_contiguous_blocks_drives_the_stride_selection():
    """The stride is applied inside contiguous_blocks output, so a genomic gap restarts phase."""
    w = [(0, 500, 0), (250, 750, 1), (500, 1000, 2), (90000, 90500, 3), (90250, 90750, 4)]
    blocks = covscan.contiguous_blocks(w, 1000)
    assert [len(b) for b in blocks] == [3, 2]
    sel = [c for b in blocks for k, (_s, _e, c) in enumerate(b) if k % 2 == 0]
    assert sel == [0, 2, 3]          # phase restarts at the gap, so column 3 is kept


def test_merge_scales_keeps_the_narrow_extent_when_the_annulus_is_empty():
    """Wide pass over-reached: the true event is narrow, the annulus carries nothing."""
    narrow = dict(chrom="c1", a=100000, b=120000, dir="dup", sep=9.0, carriers=("S1", "S2"))
    wide = dict(chrom="c1", a=90000, b=135000, dir="dup", sep=6.0, carriers=("S1", "S2"))
    calls = []

    def annulus(chrom, wa, wb, na, nb, carriers):
        calls.append((wa, wb, na, nb))
        return 0.4                      # flanks are flat -> the wide extent is not real

    out = covscan.merge_scales([narrow, wide], annulus, keep_larger_frac=0.5)
    assert len(out) == 1
    assert (out[0]["a"], out[0]["b"]) == (100000, 120000)
    assert calls, "the annulus must actually be scored, not assumed"


def test_merge_scales_keeps_the_wide_extent_when_the_annulus_carries_the_event():
    """Narrow pass caught a strong sub-region of a genuinely wide, weak event."""
    narrow = dict(chrom="c1", a=100000, b=120000, dir="dup", sep=9.0, carriers=("S1",))
    wide = dict(chrom="c1", a=80000, b=160000, dir="dup", sep=6.0, carriers=("S1",))
    out = covscan.merge_scales([narrow, wide],
                               lambda *a, **k: 7.0,   # annulus is elevated too
                               keep_larger_frac=0.5)
    assert len(out) == 1
    assert (out[0]["a"], out[0]["b"]) == (80000, 160000)


def test_merge_scales_cannot_decide_on_signal_strength_alone():
    """The narrow candidate is the stronger one in both cases, so strength cannot decide and the
    annulus has to be scored."""
    narrow = dict(chrom="c1", a=100000, b=120000, dir="dup", sep=9.0, carriers=("S1",))
    wide = dict(chrom="c1", a=80000, b=160000, dir="dup", sep=6.0, carriers=("S1",))
    empty = covscan.merge_scales([narrow, wide], lambda *a, **k: 0.2, keep_larger_frac=0.5)
    full = covscan.merge_scales([narrow, wide], lambda *a, **k: 7.0, keep_larger_frac=0.5)
    # identical inputs and identical separations, opposite outcomes -- decided only by the annulus
    assert (empty[0]["a"], empty[0]["b"]) != (full[0]["a"], full[0]["b"])


def test_merge_scales_leaves_disjoint_and_opposite_direction_candidates_alone():
    a = dict(chrom="c1", a=100, b=200, dir="dup", sep=5.0, carriers=("S1",))
    b = dict(chrom="c1", a=9000, b=9900, dir="dup", sep=4.0, carriers=("S1",))
    c = dict(chrom="c1", a=100, b=200, dir="del", sep=4.5, carriers=("S1",))
    out = covscan.merge_scales([a, b, c], lambda *a_, **k: 0.0, keep_larger_frac=0.5)
    assert len(out) == 3


def test_genes_overlapped_is_separate_from_footprint_capture():
    """A catalogued footprint can sit tens of kb from its own gene, so touching the footprint must not
    be reported as hitting the gene."""
    creg = [("MDR1", "c5", 778906, 991721, 957890, 962149)]
    known = [("PfMDR1_dup_1", "MDR1", "c5", 860000, 900000)]
    # a candidate over the MDR1 footprint but nowhere near the gene body
    assert covscan.genes_overlapped("c5", 862252, 874252, creg) == []
    fid, gene, frac = covscan.footprint_capture("c5", 862252, 874252, known)
    assert gene == "MDR1" and frac > 0.2          # reported, but as footprint capture only
    # a candidate over the gene body itself
    assert covscan.genes_overlapped("c5", 955000, 965000, creg) == ["MDR1"]
    # capture is a fraction of the footprint, so a wide candidate swallowing it scores ~1
    assert covscan.footprint_capture("c5", 800000, 950000, known)[2] == pytest.approx(1.0)
    # nothing to report when there is no catalogued span nearby
    assert covscan.footprint_capture("c5", 100, 200, known) == ("", "", 0.0)


def test_track_defaults_to_the_call_regions_not_the_genome():
    """The track is for plotting a locus. Genome-wide is n_samples x n_windows rows, so it has to be
    requested."""
    by = {"c1": [(0, 500, 0), (500, 1000, 1), (1000, 1500, 2)]}
    fine = [1, 2]
    assert covscan.track_columns(by, 3, fine) == [1, 2]
    assert covscan.track_columns(by, 3, fine, genome=True) == [0, 1, 2]
    # an explicit BED wins over both
    assert covscan.track_columns(by, 3, fine, bed={"c1": [(0, 400)]}, genome=True) == [0]


def test_track_falls_back_to_the_genome_without_call_regions():
    """No call regions means no fine columns; scoping to them would emit an empty track."""
    by = {"c1": [(0, 500, 0), (500, 1000, 1)]}
    assert covscan.track_columns(by, 2, []) == [0, 1]


def test_pick_donor_requires_similarity_not_size():
    """A dissimilar donor can inflate every z in the recipient, so size must never win over profile
    similarity."""
    rng = np.random.default_rng(0)
    base = rng.normal(size=400)
    cent = {
        "small": base,
        "similar": base + rng.normal(scale=0.3, size=400),   # well correlated
        "huge_but_wrong": -base,                             # anti-correlated, many refs
    }
    counts = {"small": 12, "similar": 150, "huge_but_wrong": 9000}
    assert covscan.pick_donor(cent, counts, "small", 0.5, 100)[0] == "similar"
    # nothing clears the floor -> no rescue rather than a bad one
    assert covscan.pick_donor({"small": base, "huge_but_wrong": -base},
                              {"small": 12, "huge_but_wrong": 9000}, "small", 0.5, 100) is None


def test_pick_donor_ignores_underpowered_groups():
    """A donor that is itself small has nothing to lend."""
    rng = np.random.default_rng(1)
    base = rng.normal(size=400)
    cent = {"small": base, "twin": base + rng.normal(scale=0.1, size=400)}
    assert covscan.pick_donor(cent, {"small": 12, "twin": 30}, "small", 0.5, 100) is None
    assert covscan.pick_donor(cent, {"small": 12, "twin": 300}, "small", 0.5, 100)[0] == "twin"


def test_group_centroid_is_the_member_median():
    """Same definition as cluster.centroids(), so the donor search agrees with the clustering that
    produced the groups. Median, so a handful of outlying members cannot move it."""
    sub = np.array([[1.0, 1.0], [1.0, 1.0], [9.0, 9.0]])
    assert list(covscan.group_centroid(sub)) == [1.0, 1.0]


def test_read_bed_named_keeps_the_reason():
    """A blacklist entry keeps its reason, so a dropped candidate can be explained."""
    import tempfile, os
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        fh.write("# comment\nchr1\t100\t200\trecurrent_3cohort_del;frac=a:0.2\nchr1\t300\t400\t\n")
        fn = fh.name
    try:
        bl = covscan.read_bed_named(fn)
        assert bl["chr1"][0] == (100, 200, "recurrent_3cohort_del;frac=a:0.2")
        # no name column -> fall back to the coordinates, never an empty reason
        assert bl["chr1"][1] == (300, 400, "chr1:300-400")
    finally:
        os.unlink(fn)


def test_blacklist_overlap_is_half_open():
    """Candidate [a,b) hits a blacklist [s,e) iff e > a and s < b; touching bounds do not hit."""
    bl = {"chr1": [(1000, 2000, "artifact")]}
    def hit(a, b):
        return sorted({nm for s, e, nm in bl.get("chr1", []) if e > a and s < b})
    assert hit(1500, 1600) == ["artifact"]     # inside
    assert hit(500, 1500) == ["artifact"]      # straddles the start
    assert hit(500, 1000) == []                # abuts the start, no overlap
    assert hit(2000, 2500) == []               # abuts the end, no overlap
    assert hit(500, 2500) == ["artifact"]      # encloses


def test_read_dup_l2r_optional_column(tmp_path):
    """No dup_l2r column -> empty dict, so the global default applies."""
    f = tmp_path / "cr.tsv"
    f.write_text("gene\tchrom\tcall_start\tcall_end\tgene_start\tgene_end\n"
                 "MDR1\tc\t1\t2\t1\t2\n")
    assert covscan.read_dup_l2r(str(f)) == {}


def test_read_dup_l2r_reads_and_skips_blanks(tmp_path):
    """A blank cell means 'use the default for this locus', not 0.0, which would make dup_sep 0 and
    collapse the threshold to zero."""
    f = tmp_path / "cr.tsv"
    f.write_text("gene\tchrom\tcall_start\tcall_end\tgene_start\tgene_end\tdup_l2r\n"
                 "MDR1\tc\t1\t2\t1\t2\t1.14\n"
                 "CRT\tc\t1\t2\t1\t2\t\n")
    got = covscan.read_dup_l2r(str(f))
    assert got == {"MDR1": 1.14}
    assert "CRT" not in got


@pytest.mark.parametrize("gene,gs,ge,chrom_len,expect_reach", [
    ("hrp3", 2840727, 2841703, 2925236, True),    # 84 kb from the end
    ("hrp2", 1374236, 1375299, 1472805, True),    # 98 kb
    ("plasmepsin2", 293471, 294832, 3291936, False),   # 293 kb
    ("K13", 1724816, 1726997, 2925236, False),    # 1198 kb
])
def test_del_reach_is_subtelomeric_only(gene, gs, ge, chrom_len, expect_reach):
    """The reach assumes the deletion runs to the telomere, so it must not apply mid-chromosome.

    Gated on distance to the contig end, not the region class: the hrp2 and hrp3 regions are labelled
    `Core`, so a class-based gate would exclude them.
    """
    telo_dist = min(gs, chrom_len - ge)
    assert (telo_dist <= 150000) is expect_reach, (
        f"{gene} sits {telo_dist/1000:.0f} kb from the nearer contig end")


# --------------------------------------------------------------------------- #
# neutral floor: a small clean null beats a large contaminated one
# --------------------------------------------------------------------------- #
def test_neutral_null_is_used_even_below_ref_min_n():
    """Carriers are not noisy, so in a carrier-dominated group selection on dispersion alone builds the
    null from carriers. Neutrals are used even when they cannot supply the full `ref_min_n`."""
    import numpy as np
    from pf_cnv.covscan import reference_samples
    disp = np.full(94, 0.1)                 # every sample is clean by dispersion
    neutral = np.zeros(94, dtype=bool); neutral[:17] = True
    r = reference_samples(disp, 0.35, 0.25, 50, neutral, neutral_floor=10)
    assert r.sum() == 17, "17 neutrals must be preferred over a larger dispersion-selected set"
    # `(r & neutral).all()` would be the wrong check: it is False at positions outside both masks
    assert not bool((r & ~neutral).any()), "every reference must be neutral"


def test_below_the_floor_it_still_falls_back():
    """Below the floor, a handful of references is a worse null than a contaminated one."""
    import numpy as np
    from pf_cnv.covscan import reference_samples
    disp = np.full(20, 0.1)
    neutral = np.zeros(20, dtype=bool); neutral[:4] = True
    r = reference_samples(disp, 0.35, 0.25, 50, neutral, neutral_floor=10)
    assert r.sum() == 20, "4 neutrals is below the floor -> dispersion-only fallback"


def test_no_neutral_list_is_unchanged_behaviour():
    import numpy as np
    from pf_cnv.covscan import reference_samples
    disp = np.array([0.1, 0.1, 0.1, 0.5, 0.5])
    assert list(reference_samples(disp, 0.35, 0.25, 2)) == [True, True, True, False, False]


# --- footprint selection ---------------------------------------------------------------
# A locus can catalogue many spans, and the one that becomes the sample's row decides its call.
# Ranking on |z| favours the widest span, because an aggregate z grows with the window count, and the
# widest span has the most diluted cn_est.

def test_footprint_pref_ranks_on_z_by_default():
    """The default ranks on |z|, so the longer span wins despite its diluted cn_est."""
    narrow = covscan.footprint_pref("MDR1", z=10.8, cn=1.90, n_windows=29)
    wide = covscan.footprint_pref("MDR1", z=14.6, cn=1.465, n_windows=71)
    assert wide > narrow


def test_footprint_pref_fit_mode_prefers_the_better_copy_estimate():
    """The wide span has the higher z and must still lose on fit."""
    narrow = covscan.footprint_pref("MDR1", z=10.8, cn=1.90, n_windows=29, mode="fit")
    wide = covscan.footprint_pref("MDR1", z=14.6, cn=1.465, n_windows=71, mode="fit")
    assert narrow > wide


def test_footprint_pref_direction_beats_magnitude_in_both_modes():
    """A depletion at a duplication locus must never outrank a duplication, however strong."""
    for mode in ("z", "fit"):
        depletion = covscan.footprint_pref("MDR1", z=-40.0, cn=0.2, n_windows=99, mode=mode)
        weak_dup = covscan.footprint_pref("MDR1", z=4.1, cn=1.3, n_windows=20, mode=mode)
        assert weak_dup > depletion, mode
    # ... and the sign flips at a deletion locus, where hrp names carry the direction
    assert (covscan.footprint_pref("hrp3", z=-9.0, cn=0.1, n_windows=20, mode="fit")
            > covscan.footprint_pref("hrp3", z=9.0, cn=2.0, n_windows=20, mode="fit"))


def test_footprint_pref_fit_ignores_tiny_spans_but_still_orders_them():
    """A 2-window span can post a high cn_est on noise; it must not win on fit."""
    tiny = covscan.footprint_pref("MDR1", z=5.0, cn=4.0, n_windows=2, mode="fit")
    real = covscan.footprint_pref("MDR1", z=8.0, cn=1.6, n_windows=40, mode="fit")
    assert real > tiny
    assert covscan.footprint_pref("MDR1", z=9.0, cn=4.0, n_windows=2, mode="fit") > tiny


def test_footprint_pref_fit_tolerates_a_missing_copy_estimate():
    nan_cn = covscan.footprint_pref("MDR1", z=12.0, cn=float("nan"), n_windows=40, mode="fit")
    real = covscan.footprint_pref("MDR1", z=6.0, cn=1.5, n_windows=40, mode="fit")
    assert real > nan_cn, "a footprint with no copy estimate cannot win on fit"


# --- runner-up margin (multiplicity correction) ----------------------------------------
# The best fit among many catalogued spans is a maximum statistic: in a negative sample it is whichever
# span looks most amplified by chance. The margin requires one span to fit clearly better than the rest.

_Z = [10.8, 14.6]          # the narrow span has the lower z ...
_CN = [1.90, 1.465]        # ... and the better copy estimate
_NW = [29, 71]


def test_select_footprint_z_mode_takes_the_wider_span():
    assert covscan.select_footprint("MDR1", _Z, _CN, _NW) == 1


def test_select_footprint_fit_takes_the_better_fit_when_the_margin_is_met():
    assert covscan.select_footprint("MDR1", _Z, _CN, _NW, mode="fit", fit_margin=0.2) == 0


def test_select_footprint_falls_back_to_z_when_the_margin_is_not_met():
    """0.90 vs 0.465 is a 0.435-copy gap; asking for 0.6 must return the conservative pick."""
    assert covscan.select_footprint("MDR1", _Z, _CN, _NW, mode="fit", fit_margin=0.6) == 1


def test_select_footprint_margin_is_measured_against_the_runner_up_not_the_field():
    """Three candidates: the top two are near-tied, so a clear third must not rescue the winner."""
    z, cn, nw = [5.0, 6.0, 7.0], [2.00, 1.95, 1.10], [30, 30, 30]
    assert covscan.select_footprint("MDR1", z, cn, nw, mode="fit", fit_margin=0.3) == 2  # z winner
    assert covscan.select_footprint("MDR1", z, cn, nw, mode="fit", fit_margin=0.02) == 0


def test_select_footprint_single_candidate_needs_no_margin():
    assert covscan.select_footprint("MDR1", [8.0], [1.7], [30], mode="fit", fit_margin=5.0) == 0


def test_select_footprint_direction_filters_before_anything_else():
    """A huge depletion at a duplication locus is excluded from the pool, not merely outranked."""
    z, cn, nw = [-40.0, 4.2], [0.15, 1.6], [80, 30]
    assert covscan.select_footprint("MDR1", z, cn, nw, mode="fit", fit_margin=0.1) == 1
    assert covscan.select_footprint("MDR1", z, cn, nw) == 1
    # with nothing aligned, the strongest is still reported so the row shows the disagreement
    assert covscan.select_footprint("MDR1", [-40.0, -5.0], [0.15, 0.9], [80, 30]) == 0


def test_pooled_groups_find_a_donor_when_gc_correction_is_on(tmp_path, monkeypatch):
    """Pooled small groups are matched to a donor on uncorrected coverage, like every other group.

    All samples here share one GC trend. It is what makes the groups alike, and GC correction removes
    it, so a profile taken after the correction matches nothing.
    """
    import csv
    import gzip
    import pysam
    rng = np.random.default_rng(0)
    n_win, size = 400, 500
    gc = rng.uniform(0.1, 0.4, n_win)
    fasta = tmp_path / "ref.fasta"
    with open(fasta, "w") as fh:
        fh.write(">c1\n")
        for g in gc:
            k = int(round(g * size))
            fh.write("G" * k + "A" * (size - k) + "\n")
    pysam.faidx(str(fasta))

    cov = tmp_path / "cov"
    cov.mkdir()
    cohort = {f"big{i:03d}": "big" for i in range(130)}
    cohort.update({f"a{i:02d}": "small_a" for i in range(10)})
    cohort.update({f"b{i:02d}": "small_b" for i in range(10)})
    for s in cohort:
        depth = 50 * 2 ** (3 * (gc - gc.mean()) + rng.normal(0, 0.05, n_win))
        with gzip.open(cov / f"{s}.regions.bed.gz", "wt") as fh:
            for j, d in enumerate(depth):
                fh.write(f"c1\t{j * size}\t{(j + 1) * size}\t{d:.3f}\n")
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("sample\tcohort\n" + "".join(f"{s}\t{c}\n" for s, c in cohort.items()))
    control = tmp_path / "control.bed"
    control.write_text(f"c1\t0\t{n_win * size}\n")

    monkeypatch.setattr("sys.argv", [
        "covscan", "--regions", str(cov), "--control-bed", str(control),
        "--cohort-manifest", str(manifest), "--gc-fasta", str(fasta), "--gc-min-bin", "10",
        "--out-prefix", str(tmp_path / "out")])
    assert not covscan.main()

    with open(tmp_path / "out_samples.tsv", newline="") as fh:
        rows = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert {rows[s]["cohort"] for s in cohort if s[0] == "a"} == {"pooled"}
    assert {rows[s]["null_source"].split(":r=")[0] for s in cohort if not s.startswith("big")} == {
        "rescued:big"}
    assert {rows[s]["null_source"] for s in cohort if s.startswith("big")} == {"own"}
