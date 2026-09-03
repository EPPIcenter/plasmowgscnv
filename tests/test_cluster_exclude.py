"""Clustering must not see the known CNV loci.

Measured on the 2204-sample run: 4 windows of 2083 (0.19% of the genome scanned) explained 60.7% of
the centroid separation between the chr05/chr07 carrier cluster and its nearest neighbour, because a
COMPLETE deletion is ~8x larger in log-depth than any library-bias difference (|diff| 8.0 and 7.6 vs
a genuine between-cluster ~1.0). Carriers therefore self-segregate: 92% of chr05/chr07 carriers, 51%
of hrp3 and 43% of hrp2 landed in a single cluster each, and the chr05/chr07 one had 8 neutrals --
below gcnv_min_cluster_neutrals, so gCNV skipped it and 108 samples got no coverage call.
"""

import numpy as np

from pf_cnv.cluster import build_matrix, read_exclude_regions


def test_reads_both_asset_schemas(tmp_path):
    f = tmp_path / "regions.tsv"
    f.write_text("gene\tchrom\tcall_start\tcall_end\n"
                 "hrp3\tPf3D7_13_v3\t2835727\t2846703\n"
                 "chr05del\tPf3D7_05_v3\t1296226\t1321390\n")
    e = read_exclude_regions([f])
    assert e["Pf3D7_13_v3"] == [(2835727, 2846703)]
    assert e["Pf3D7_05_v3"] == [(1296226, 1321390)]


def test_none_and_empty_are_no_ops():
    assert read_exclude_regions(None) == {}
    assert read_exclude_regions([]) == {}


def _regions_file(tmp_path, name, depths):
    import gzip
    p = tmp_path / f"{name}.regions.bed.gz"
    with gzip.open(p, "wt") as fh:
        for (c, a, b), d in depths.items():
            fh.write(f"{c}\t{a}\t{b}\t{d}\n")
    return str(p)


def test_windows_overlapping_a_known_locus_are_dropped(tmp_path):
    # three windows; the middle one sits inside the chr05 deletion arm
    grid = {("Pf3D7_05_v3", 1000, 2000): 50.0,
            ("Pf3D7_05_v3", 1300000, 1310000): 50.0,   # inside chr05del
            ("Pf3D7_05_v3", 1400000, 1410000): 50.0}
    files = [_regions_file(tmp_path, f"s{i}", grid) for i in range(3)]
    _s, win, mat = build_matrix(files, 0.9, 1.0)
    assert len(win) == 3 and mat.shape[1] == 3
    excl = {"Pf3D7_05_v3": [(1296226, 1321390)]}
    _s, win2, mat2 = build_matrix(files, 0.9, 1.0, exclude=excl)
    assert len(win2) == 2 and mat2.shape[1] == 2
    assert ("Pf3D7_05_v3", 1300000, 1310000) not in win2


def test_a_complete_deletion_would_otherwise_dominate_the_centroid(tmp_path):
    """The quantitative reason for the exclusion, in miniature: one deleted window outweighs
    genuine bias differences across every other window combined."""
    win = [("Pf3D7_05_v3", 1300000, 1310000)] + [("Pf3D7_01_v3", i * 10000, (i + 1) * 10000)
                                                 for i in range(50)]
    carrier = np.array([0.5] + [50.0 * 1.02] * 50)     # arm deleted, 2% bias offset elsewhere
    neutral = np.array([50.0] + [50.0] * 50)
    d_all = float(np.linalg.norm(np.log2(carrier) - np.log2(neutral)))
    d_excl = float(np.linalg.norm(np.log2(carrier[1:]) - np.log2(neutral[1:])))
    assert d_all > 5 * d_excl, (
        "one complete-deletion window must dominate 50 bias-offset windows -- this is why "
        "carriers self-segregate when the call regions are left in")
