"""covscan core logic.

The two properties worth pinning are the ones that were wrong first time round: runs are measured
in genomic SPAN (step-1 sliding windows are near-perfectly correlated, so a run of N windows is
nearly free -- that produced 102k segments on 374 samples), and subtelomeric integrity takes the
MEDIAN across contigs so a real one-contig event does not look like a degraded library.
"""

import numpy as np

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
