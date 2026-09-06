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
