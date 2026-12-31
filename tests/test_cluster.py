"""cluster: normalisation removes global depth; clustering recovers known bias groups."""

import numpy as np

from pf_cnv.cluster import cluster, normalise


def test_normalise_removes_global_depth():
    # same bias shape, one sample 3x deeper -> identical after per-sample median normalise
    shape = np.array([1.0, 2.0, 0.5, 1.5, 1.0])
    mat = np.vstack([shape * 10, shape * 30])
    out = normalise(mat)
    assert np.allclose(out[0], out[1], atol=1e-9)


def test_cluster_recovers_two_bias_groups():
    rng = np.random.RandomState(0)
    n_win = 200
    bias_a = rng.rand(n_win) + 0.5
    bias_b = rng.rand(n_win) + 0.5
    # 6 samples of bias A (varying depth), 6 of bias B
    rows = []
    for i in range(6):
        rows.append(bias_a * (5 + i))       # group A, different depths
    for i in range(6):
        rows.append(bias_b * (5 + i))       # group B
    mat = np.vstack(rows)
    logrel = normalise(mat)
    labels, _ = cluster(logrel, k=2, distance_threshold=None, method="ward")
    # first 6 share a label, last 6 share the other
    assert len(set(labels[:6])) == 1
    assert len(set(labels[6:])) == 1
    assert labels[0] != labels[6]
