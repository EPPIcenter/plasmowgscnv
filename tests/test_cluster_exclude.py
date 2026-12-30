"""Clustering must not see the known CNV loci.

A complete deletion is much larger in log depth than any library-bias difference, so a few deleted
windows can dominate the distance between samples. Carriers then cluster together, in a cluster that
may have too few CNV-neutral samples to train gCNV on.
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
    """One deleted window outweighs small bias differences across every other window combined."""
    win = [("Pf3D7_05_v3", 1300000, 1310000)] + [("Pf3D7_01_v3", i * 10000, (i + 1) * 10000)
                                                 for i in range(50)]
    carrier = np.array([0.5] + [50.0 * 1.02] * 50)     # arm deleted, 2% bias offset elsewhere
    neutral = np.array([50.0] + [50.0] * 50)
    d_all = float(np.linalg.norm(np.log2(carrier) - np.log2(neutral)))
    d_excl = float(np.linalg.norm(np.log2(carrier[1:]) - np.log2(neutral[1:])))
    assert d_all > 5 * d_excl, (
        "one complete-deletion window must dominate 50 bias-offset windows, which is why carriers "
        "cluster together when the call regions are left in")


# --------------------------------------------------------------------------- #
# --out-profile median_depth must be raw depth, not the post-normalise array
# --------------------------------------------------------------------------- #
def test_normalise_inplace_really_does_mutate_its_input():
    """normalise(inplace=True) overwrites its input, so raw depth must be read before it is called."""
    from pf_cnv.cluster import normalise
    mat = np.array([[10.0, 20.0, 40.0], [5.0, 5.0, 5.0]])
    before = mat.copy()
    out = normalise(mat, inplace=True)
    assert out is mat, "inplace=True must return the same object it was given"
    assert not np.allclose(mat, before), "inplace=True must overwrite the caller's array"


def test_median_of_a_normalised_matrix_is_zero_by_construction():
    """normalise() divides each row by its own median and takes log2, so the row median is log2(1) = 0.
    A median_depth column of zeros therefore means it was read after an in-place normalise.

    It is only approximately 0 with an even column count, where the median is the mean of the two
    middle values. At the 2 decimals the profile writer uses, both print as 0.00."""
    from pf_cnv.cluster import normalise
    rng = np.random.default_rng(0)
    for n_win in (400, 401):
        mat = rng.gamma(shape=4.0, scale=12.0, size=(6, n_win))
        logrel = normalise(mat, inplace=True)
        med = np.median(logrel, axis=1)
        assert np.allclose(med, 0.0, atol=1e-3), (n_win, med)
        # float() so a tiny negative, which formats as "-0.00", still compares equal
        assert all(float(f"{m:.2f}") == 0.0 for m in med), "must print as 0.00"


def test_profile_reports_raw_depth(tmp_path):
    """End-to-end: the written median_depth must track the real per-sample depth."""
    import gzip, subprocess, sys, csv
    depths = {"lo": 8.0, "hi": 80.0}
    for name, d in depths.items():
        p = tmp_path / f"{name}.regions.bed.gz"
        with gzip.open(p, "wt") as fh:
            for i in range(60):
                fh.write(f"Pf3D7_01_v3\t{i*10000}\t{(i+1)*10000}\t{d}\n")
    out, prof = tmp_path / "manifest.tsv", tmp_path / "profile.tsv"
    r = subprocess.run([sys.executable, "-m", "pf_cnv.cluster",
                        "--regions", str(tmp_path), "--k", "1",
                        "--out", str(out), "--out-profile", str(prof)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    got = {x["sample"]: float(x["median_depth"])
           for x in csv.DictReader(open(prof), delimiter="\t")}
    assert got == depths, f"median_depth must be raw depth, got {got}"
    assert not all(v == 0.0 for v in got.values()), "median_depth read after normalise"


# --------------------------------------------------------------------------- #
# --min-median-depth: drop shallow samples and report them
# --------------------------------------------------------------------------- #
def _depth_file(tmp_path, name, depth, n=60):
    import gzip
    p = tmp_path / f"{name}.regions.bed.gz"
    with gzip.open(p, "wt") as fh:
        for i in range(n):
            fh.write(f"Pf3D7_01_v3\t{i*10000}\t{(i+1)*10000}\t{depth}\n")
    return p


def _run_cluster(tmp_path, *extra):
    import subprocess, sys
    out, prof, exc = (tmp_path / "m.tsv", tmp_path / "p.tsv", tmp_path / "x.tsv")
    r = subprocess.run([sys.executable, "-m", "pf_cnv.cluster", "--regions", str(tmp_path),
                        "--k", "1", "--out", str(out), "--out-profile", str(prof),
                        "--out-excluded", str(exc), *extra],
                       capture_output=True, text=True)
    return r, out, prof, exc


def test_depth_gate_drops_shallow_and_reports_them(tmp_path):
    import csv
    for nm, d in (("deep1", 80.0), ("deep2", 75.0), ("shallow", 1.5)):
        _depth_file(tmp_path, nm, d)
    r, out, _prof, exc = _run_cluster(tmp_path, "--min-median-depth", "5")
    assert r.returncode == 0, r.stderr
    kept = {x["sample"] for x in csv.DictReader(open(out), delimiter="\t")}
    assert kept == {"deep1", "deep2"}, kept
    rows = list(csv.DictReader(open(exc), delimiter="\t"))
    assert len(rows) == 1 and rows[0]["sample"] == "shallow"
    # the report must carry both the value and the cutoff, so the cutoff can be reconsidered
    assert float(rows[0]["median_depth"]) == 1.5
    assert float(rows[0]["cutoff"]) == 5.0
    assert rows[0]["reason"] == "below_min_median_depth"


def test_gate_is_off_by_default_and_report_is_still_written(tmp_path):
    import csv
    for nm, d in (("deep", 80.0), ("shallow", 0.4)):
        _depth_file(tmp_path, nm, d)
    r, out, _prof, exc = _run_cluster(tmp_path)          # no --min-median-depth
    assert r.returncode == 0, r.stderr
    kept = {x["sample"] for x in csv.DictReader(open(out), delimiter="\t")}
    assert kept == {"deep", "shallow"}, "the gate must be off by default"
    assert list(csv.DictReader(open(exc), delimiter="\t")) == [], "header-only when nothing dropped"


def test_a_cutoff_that_would_empty_the_cohort_fails_loudly(tmp_path):
    for nm, d in (("a", 8.0), ("b", 9.0)):
        _depth_file(tmp_path, nm, d)
    r, *_ = _run_cluster(tmp_path, "--min-median-depth", "500")
    assert r.returncode != 0
    assert "removed EVERY sample" in r.stderr, r.stderr


# --------------------------------------------------------------------------- #
# signature contract: the first four build_matrix parameters may be passed by position
# --------------------------------------------------------------------------- #
def test_build_matrix_positional_contract():
    """A parameter inserted before `use_median` would silently take the value of a fourth positional
    argument. New parameters must go after it."""
    import inspect
    from pf_cnv.cluster import build_matrix
    params = list(inspect.signature(build_matrix).parameters)
    assert params[:4] == ["region_files", "min_callable_frac", "min_window_depth", "use_median"], (
        f"the first four parameters are a positional contract; got {params}")
    assert params.index("exclude") > params.index("use_median")


def test_fourth_positional_is_use_median_not_exclude(tmp_path):
    """Passing True as the fourth argument must select the median callability rule, not be taken for an
    exclusion map."""
    from pf_cnv.cluster import build_matrix
    for nm, d in (("a", 40.0), ("b", 40.0)):
        _depth_file(tmp_path, nm, d)
    files = [str(p) for p in tmp_path.glob("*.regions.bed.gz")]
    _s, win, _m = build_matrix(files, 0.9, 1.0, True)      # must not raise
    assert len(win) > 0


def test_covscan_calls_build_matrix_by_keyword():
    """The call in covscan should not rely on position."""
    import pathlib, re
    src = pathlib.Path("src/pf_cnv/covscan.py").read_text()
    m = re.search(r"build_matrix\((.*?)\)", src, re.S)
    assert m and "use_median=" in m.group(1), "covscan must pass use_median by keyword"
