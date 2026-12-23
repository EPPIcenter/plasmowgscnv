"""Fws: monoclonal samples score ~1, polyclonal samples score lower."""

import numpy as np
import pytest

from pf_cnv.fws import compute_fws, load_exclude_regions, parse_ad_table


def _synthetic():
    rng = np.random.RandomState(0)
    n_sites, n_strains, DP = 300, 8, 40
    strains = (rng.rand(n_strains, n_sites) < 0.4).astype(float)  # 0/1 genotypes
    ref, alt = [], []
    for s in range(6):  # 6 monoclonal samples (single strain -> VAF 0 or 1)
        g = strains[s % n_strains]
        alt.append(g * DP); ref.append((1 - g) * DP)
    for s in range(2):  # 2 polyclonal (50/50 mix -> VAF 0/0.5/1)
        g = (strains[s] + strains[s + 1]) / 2
        alt.append(g * DP); ref.append((1 - g) * DP)
    return np.array(ref).T, np.array(alt).T  # [sites, samples]


def test_monoclonal_high_polyclonal_low():
    ref, alt = _synthetic()
    fws, n = compute_fws(ref, alt, min_depth=10, n_bins=10, min_pop_alt_samples=2)
    mono, poly = fws[:6], fws[6:]
    assert np.nanmin(mono) > 0.9              # monoclonal ~ 1
    assert np.nanmax(poly) < np.nanmin(mono)  # polyclonal clearly lower
    assert (n[:6] > 0).all()


def test_exclude_regions_parse(tmp_path):
    p = tmp_path / "call_regions.onebased.tsv"
    p.write_text("gene\tgene_id\tchrom\tgene_start\tgene_end\tstrand\tcall_start\tcall_end\tprovenance\n"
                 "CRT\tX\tPf3D7_07_v3\t403222\t406317\t+\t401883\t442800\tnote\n")
    excl = load_exclude_regions(p)
    assert excl["Pf3D7_07_v3"] == [(401883, 442800)]


def test_parse_ad_table_column_mismatch_raises(tmp_path):
    # A multi-@RG-SM BAM inflates bcftools columns: 3 AD values per site but 2 samples given.
    # The parser must fail fast with an actionable message, not silently drop every site.
    ad = tmp_path / "ad.tsv"
    ad.write_text("Pf3D7_01_v3\t100\tA\tT\t10,5\t8,0\t9,1\n"
                  "Pf3D7_01_v3\t200\tC\tG\t12,0\t7,3\t6,6\n")
    with pytest.raises(ValueError, match="ignore-RG"):
        parse_ad_table(str(ad), ["S1", "S2"])


def test_parse_ad_table_ok_when_columns_match(tmp_path):
    """Returns plasgenomicsutils' AlleleDepths (>=0.3.0). It is NOT a (ref, alt) tuple -- unpacking
    it is what broke when the upstream API changed -- but ``.ref``/``.nonref`` still give the biallelic
    pair this pipeline reasons about, and ``nonref = depth - ref`` (the ALT depth at a biallelic SNP)."""
    ad = tmp_path / "ad.tsv"
    ad.write_text("Pf3D7_01_v3\t100\tA\tT\t10,5\t8,2\n")
    d = parse_ad_table(str(ad), ["S1", "S2"])
    assert (d.n_sites, d.n_samples) == (1, 2)
    assert d.ref.shape == (1, 2) and d.nonref.shape == (1, 2)
    assert list(d.ref[0]) == [10, 8] and list(d.nonref[0]) == [5, 2]


def test_compute_fws_accepts_the_object_and_the_two_matrices_alike(tmp_path):
    """Both call shapes must agree: the object form is what main() uses now, the two-matrix form is
    what the older call sites (and the synthetic fixtures here) still pass."""
    ad = tmp_path / "ad.tsv"
    ad.write_text("\n".join(
        f"Pf3D7_01_v3\t{100 + i}\tA\tT\t20,0\t10,10" for i in range(30)) + "\n")
    d = parse_ad_table(str(ad), ["S1", "S2"])
    a, na = compute_fws(d, min_depth=5, n_bins=5, min_pop_alt_samples=1)
    b, nb = compute_fws(d.ref, d.nonref, min_depth=5, n_bins=5, min_pop_alt_samples=1)
    np.testing.assert_array_equal(np.nan_to_num(a), np.nan_to_num(b))
    np.testing.assert_array_equal(na, nb)


def test_main_runs_end_to_end_and_writes_the_table(tmp_path, capsys):
    """Covers main(), which the other tests do not touch -- and which is where the upstream API
    change actually bit: parse_ad_table's result is consumed there, not in the wrappers."""
    ad = tmp_path / "ad.tsv"
    ad.write_text("\n".join(
        f"Pf3D7_01_v3\t{1000 + i}\tA\tT\t{20 if i % 3 else 0},{0 if i % 3 else 20}\t10,10"
        for i in range(60)) + "\n")
    samples = tmp_path / "s.txt"
    samples.write_text("S1\nS2\n")
    out = tmp_path / "fws.tsv"
    from pf_cnv.fws import main
    rc = main(["--ad-table", str(ad), "--samples", str(samples), "--out", str(out),
               "--min-depth", "5", "--n-bins", "5", "--min-pop-alt-samples", "1"])
    assert rc == 0
    hdr, *rows = out.read_text().strip().split("\n")
    assert hdr.split("\t") == ["sample", "fws", "n_sites", "monoclonal"]
    got = {r.split("\t")[0]: r.split("\t") for r in rows}
    assert set(got) == {"S1", "S2"}
    assert got["S1"][3] == "True" and got["S2"][3] == "False"


# --------------------------------------------------------------------------- #
# version-agnostic adapter: `src/` is bind-mounted while plasgenomicsutils is baked into the image,
# so this module routinely runs against a library version it was not developed on.
# --------------------------------------------------------------------------- #
def test_ref_alt_accepts_both_library_return_shapes():
    from pf_cnv.fws import ref_alt

    class NewStyle:                      # >=0.3.0 AlleleDepths
        ref = np.array([[10.0, 8.0]])
        nonref = np.array([[5.0, 2.0]])

    r1, a1 = ref_alt(NewStyle())
    r2, a2 = ref_alt((np.array([[10.0, 8.0]]), np.array([[5.0, 2.0]])))   # <=0.2.x tuple
    r3, a3 = ref_alt(np.array([[10.0, 8.0]]), np.array([[5.0, 2.0]]))     # explicit two-matrix
    for r, a in ((r1, a1), (r2, a2), (r3, a3)):
        assert list(r[0]) == [10.0, 8.0] and list(a[0]) == [5.0, 2.0]


def test_main_survives_a_library_that_returns_a_TUPLE(tmp_path, monkeypatch):
    """The live failure: an older plasgenomicsutils returns (ref, alt), and reading `.n_sites` off it
    raised `AttributeError: 'tuple' object has no attribute 'n_sites'` mid-run."""
    import pf_cnv.fws as f
    real = f.read_ad_table
    monkeypatch.setattr(f, "read_ad_table",
                        lambda *a, **k: tuple(x for x in _pair(real(*a, **k))))
    ad = tmp_path / "ad.tsv"
    ad.write_text("\n".join(
        f"Pf3D7_01_v3\t{1000 + i}\tA\tT\t{20 if i % 3 else 0},{0 if i % 3 else 20}\t10,10"
        for i in range(60)) + "\n")
    samples = tmp_path / "s.txt"; samples.write_text("S1\nS2\n")
    out = tmp_path / "fws.tsv"
    assert f.main(["--ad-table", str(ad), "--samples", str(samples), "--out", str(out),
                   "--min-depth", "5", "--n-bins", "5", "--min-pop-alt-samples", "1"]) == 0
    rows = out.read_text().strip().split("\n")[1:]
    got = {r.split("\t")[0]: r.split("\t")[3] for r in rows}
    assert got == {"S1": "True", "S2": "False"}


def _pair(d):
    """Force whatever the installed library returns into the OLD (ref, alt) tuple shape."""
    from pf_cnv.fws import ref_alt
    return ref_alt(d)


# --------------------------------------------------------------------------- #
# per-group Fws (--meta)
# --------------------------------------------------------------------------- #
def _two_populations(tmp_path, n_a=6, n_b=6):
    """Two populations drifted from a shared ancestor (Balding-Nichols, Fst 0.3), so pooling
    inflates Hs. The last sample of A is an 80/20 mixture of two A strains.

    Drift, not fixed differences: the estimator weights MAF bins equally, so sites fixed between the
    populations all land in ONE bin and barely move a pooled Fws."""
    rng = np.random.RandomState(1)
    n_sites, k = 3000, (1 - 0.3) / 0.3
    anc = rng.beta(0.5, 0.5, n_sites) * 0.96 + 0.02
    A = (rng.rand(n_a, n_sites) < rng.beta(anc * k, (1 - anc) * k)).astype(float)
    B = (rng.rand(n_b, n_sites) < rng.beta(anc * k, (1 - anc) * k)).astype(float)
    A[-1] = 0.8 * A[0] + 0.2 * A[1]
    g = np.vstack([A, B])
    ad = tmp_path / "ad.tsv"
    ad.write_text("".join(
        f"Pf3D7_01_v3\t{100 + i}\tA\tT\t" + "\t".join(f"{int((1 - v) * 40)},{int(v * 40)}" for v in g[:, i])
        + "\n" for i in range(n_sites)))
    samples = [f"A{i}" for i in range(n_a)] + [f"B{i}" for i in range(n_b)]
    (tmp_path / "s.txt").write_text("\n".join(samples) + "\n")
    return ad, samples


def _run(tmp_path, ad, *extra):
    from pf_cnv.fws import main
    out = tmp_path / "out.tsv"
    assert main(["--ad-table", str(ad), "--samples", str(tmp_path / "s.txt"), "--out", str(out),
                 *map(str, extra)]) == 0
    hdr, *rows = [x.split("\t") for x in out.read_text().rstrip("\n").split("\n")]
    return {r[0]: dict(zip(hdr, r)) for r in rows}


def _meta(tmp_path, text):
    f = tmp_path / "meta.tsv"
    f.write_text(text)
    return f


def test_pooling_overstates_fws_and_grouping_corrects_it(tmp_path):
    ad, samples = _two_populations(tmp_path, 40, 40)
    meta = _meta(tmp_path, "sample\tpopulation\n" + "".join(f"{s}\t{s[0]}\n" for s in samples))
    pooled, got = _run(tmp_path, ad), _run(tmp_path, ad, "--meta", meta)
    assert float(got["A39"]["fws"]) < float(pooled["A39"]["fws"]) - 0.05
    assert got["A39"]["fws_pooled"] == pooled["A39"]["fws"]
    assert got["A39"]["fws_group"] == "A" and got["A39"]["fws_basis"] == "group"
    assert float(got["A0"]["fws"]) == 1.0, "a clonal sample is 1 against any population"


def test_a_group_scores_exactly_as_if_it_were_run_alone(tmp_path):
    ad, samples = _two_populations(tmp_path)
    d = parse_ad_table(str(ad), samples)
    kw = dict(min_depth=10, n_bins=10, min_pop_alt_samples=2)
    from pf_cnv.fws import grouped_fws
    fws, n, _b, _p = grouped_fws(d, [s[0] for s in samples], **kw)
    alone, n_alone = compute_fws(d.ref[:, :6], d.nonref[:, :6], **kw)
    np.testing.assert_array_equal(fws[:6], alone)
    np.testing.assert_array_equal(n[:6], n_alone)


def test_one_group_equals_pooled(tmp_path):
    ad, samples = _two_populations(tmp_path)
    meta = _meta(tmp_path, "sample\tpopulation\n" + "".join(f"{s}\tall\n" for s in samples))
    assert all(r["fws"] == r["fws_pooled"] for r in _run(tmp_path, ad, "--meta", meta).values())


def test_without_meta_the_table_keeps_its_four_columns(tmp_path):
    ad, _ = _two_populations(tmp_path)
    assert list(_run(tmp_path, ad)["A0"]) == ["sample", "fws", "n_sites", "monoclonal"]


def test_samples_without_a_usable_group_are_pooled_and_reported(tmp_path):
    ad, samples = _two_populations(tmp_path)
    grp = {**{s: s[0] for s in samples}, "B0": "NA", "B1": "Lone pop"}
    del grp["A0"]
    meta = _meta(tmp_path, "\ufeffid\tregion\n" + "".join(f"{s}\t{g}\n" for s, g in grp.items())
                 + "not_in_run\tC\n")
    st, by = tmp_path / "status.tsv", tmp_path / "by_group"
    got = _run(tmp_path, ad, "--meta", meta, "--group-col", "region", "--sample-col", "id",
               "--min-group-size", 5, "--status-out", st, "--by-group-dir", by)
    for s in ("A0", "B0", "B1"):
        assert got[s]["fws_basis"] == "pooled" and got[s]["fws"] == got[s]["fws_pooled"] != ""
    assert got["A0"]["fws_group"] == got["B0"]["fws_group"] == "unassigned"
    assert got["B1"]["fws_group"] == "Lone pop"

    from pf_cnv.warn import read_status
    source, rows = read_status(st)
    code = {r["sample"]: r["code"] for r in rows}
    assert source == "fws" and len(rows) == len(samples)
    assert (code["A0"], code["B1"], code["B2"], code["A1"]) == \
        ("no_group", "group_unscorable", "small_group", "ok")
    assert sorted(f.name for f in by.iterdir()) == \
        ["A.fws.tsv", "B.fws.tsv", "Lone_pop.fws.tsv", "unassigned.fws.tsv"]
    assert sum(len(f.read_text().splitlines()) - 1 for f in by.iterdir()) == len(samples)


@pytest.mark.parametrize("text,match", [
    ("sample\tcountry\nA0\tX\n", "no column 'population'"),
    ("sample\tpopulation\nA0\tX\nA0\tY\n", "two groups"),
    ("sample\tpopulation\nzzz\tX\n", "matches none"),
])
def test_a_metadata_mistake_stops_the_run(tmp_path, text, match):
    from pf_cnv.fws import read_groups
    with pytest.raises(SystemExit, match=match):
        read_groups(_meta(tmp_path, text), ["A0", "A1"], "population")
