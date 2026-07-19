"""cluster_match: route new samples to the nearest saved coverage-bias cluster."""

import numpy as np

from pf_cnv.cluster_match import assign, read_centroids, sample_vector


def test_sample_vector_median_relative_log2():
    windows = [("c", i, i + 1) for i in range(4)]
    # depths 1,2,2,4 -> median 2 -> rel 0.5,1,1,2 -> log2 -1,0,0,1
    regions = {("c", 0, 1): 1.0, ("c", 1, 2): 2.0, ("c", 2, 3): 2.0, ("c", 3, 4): 4.0}
    v = sample_vector(regions, windows)
    assert np.allclose(v, [-1.0, 0.0, 0.0, 1.0])


def test_sample_vector_missing_window_is_neutral():
    windows = [("c", 0, 1), ("c", 1, 2), ("c", 2, 3)]
    regions = {("c", 0, 1): 2.0, ("c", 1, 2): 2.0}  # 3rd window missing
    v = sample_vector(regions, windows)
    assert v[2] == 0.0  # missing -> neutral


def test_assign_nearest_centroid():
    names = ["A", "B"]
    # two anti-correlated centroids; a vector shaped like A should pick A
    cent = np.array([[1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [-1.0, 1.0]])
    vec = np.array([1.0, -1.0, 1.0, -1.0])
    name, dist = assign(vec, cent, names, max_distance=None)
    assert name == "A" and dist < 0.01


def test_assign_outlier_rejected():
    names = ["A", "B"]
    cent = np.array([[1.0, -1.0], [-1.0, 1.0], [1.0, -1.0], [-1.0, 1.0]])
    vec = np.array([1.0, 1.0, -1.0, -1.0])  # correlates with neither
    name, dist = assign(vec, cent, names, max_distance=0.5)
    assert name == "" and dist > 0.5


def test_read_centroids_roundtrip(tmp_path):
    fn = tmp_path / "cent.tsv"
    fn.write_text("chrom\tstart\tend\tcohort1\tcohort2\n"
                  "c\t0\t1\t0.10\t-0.20\n"
                  "c\t1\t2\t-0.30\t0.40\n")
    windows, names, mat = read_centroids(fn)
    assert names == ["cohort1", "cohort2"]
    assert windows == [("c", 0, 1), ("c", 1, 2)]
    assert np.allclose(mat, [[0.10, -0.20], [-0.30, 0.40]])
