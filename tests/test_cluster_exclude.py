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


# --------------------------------------------------------------------------- #
# --out-profile median_depth must be RAW depth, not the post-normalise array
# --------------------------------------------------------------------------- #
def test_normalise_inplace_really_does_mutate_its_input():
    """The precondition for the bug below -- pin it so the aliasing can't be reintroduced."""
    from pf_cnv.cluster import normalise
    mat = np.array([[10.0, 20.0, 40.0], [5.0, 5.0, 5.0]])
    before = mat.copy()
    out = normalise(mat, inplace=True)
    assert out is mat, "inplace=True must return the same object it was given"
    assert not np.allclose(mat, before), "inplace=True must overwrite the caller's array"


def test_median_of_a_normalised_matrix_is_zero_by_construction():
    """Why the bug produced 0.00 for EVERY sample rather than plausible-looking noise: normalise()
    divides each row by its own median and takes log2, so the row median becomes log2(1) = 0. A
    column of zeros is the signature of reading `mat` after an in-place normalise.

    It is ~0 rather than exactly 0 only because an even column count makes the median the mean of
    the two middle values; at the 2 dp the profile writer uses, both print as 0.00 -- which is what
    was observed for all 2204 samples of the recluster run."""
    from pf_cnv.cluster import normalise
    rng = np.random.default_rng(0)
    for n_win in (400, 401):
        mat = rng.gamma(shape=4.0, scale=12.0, size=(6, n_win))
        logrel = normalise(mat, inplace=True)
        med = np.median(logrel, axis=1)
        assert np.allclose(med, 0.0, atol=1e-3), (n_win, med)
        # float() so a tiny negative, which formats as "-0.00", still compares equal
        assert all(float(f"{m:.2f}") == 0.0 for m in med), "prints as 0.00, as observed"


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
    assert not all(v == 0.0 for v in got.values()), "the regression: all zeros"


# --------------------------------------------------------------------------- #
# --min-median-depth: drop shallow samples, and SAY WHY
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
    # the report must carry BOTH the value and the cutoff, so the cutoff can be revisited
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
    assert kept == {"deep", "shallow"}, "off by default -- excluding is not free"
    assert list(csv.DictReader(open(exc), delimiter="\t")) == [], "header-only when nothing dropped"


def test_a_cutoff_that_would_empty_the_cohort_fails_loudly(tmp_path):
    for nm, d in (("a", 8.0), ("b", 9.0)):
        _depth_file(tmp_path, nm, d)
    r, *_ = _run_cluster(tmp_path, "--min-median-depth", "500")
    assert r.returncode != 0
    assert "removed EVERY sample" in r.stderr, r.stderr


# --------------------------------------------------------------------------- #
# signature contract: covscan calls build_matrix POSITIONALLY
# --------------------------------------------------------------------------- #
def test_build_matrix_positional_contract():
    """REGRESSION: `exclude` was inserted BEFORE `use_median`, so covscan's fourth positional
    argument (args.median_callable, a bool) silently rebound to `exclude` and the run died with
    "'bool' object has no attribute 'get'". Had it not died, use_median would have reverted to
    False and taken the median callability rule with it -- the rule that exists because
    min_callable_frac hid hrp3 entirely. Any new parameter must go AFTER use_median."""
    import inspect
    from pf_cnv.cluster import build_matrix
    params = list(inspect.signature(build_matrix).parameters)
    assert params[:4] == ["region_files", "min_callable_frac", "min_window_depth", "use_median"], (
        f"first four parameters are a positional contract with covscan.main; got {params}")
    assert params.index("exclude") > params.index("use_median")


def test_fourth_positional_is_use_median_not_exclude(tmp_path):
    """The behavioural half of the same contract: passing True fourth must select the MEDIAN
    callability rule, not be mistaken for an exclusion map."""
    from pf_cnv.cluster import build_matrix
    for nm, d in (("a", 40.0), ("b", 40.0)):
        _depth_file(tmp_path, nm, d)
    files = [str(p) for p in tmp_path.glob("*.regions.bed.gz")]
    _s, win, _m = build_matrix(files, 0.9, 1.0, True)      # must not raise
    assert len(win) > 0


def test_covscan_calls_build_matrix_by_keyword():
    """Belt and braces: the call site itself should not rely on position."""
    import pathlib, re
    src = pathlib.Path("src/pf_cnv/covscan.py").read_text()
    m = re.search(r"build_matrix\((.*?)\)", src, re.S)
    assert m and "use_median=" in m.group(1), "covscan must pass use_median by keyword"
