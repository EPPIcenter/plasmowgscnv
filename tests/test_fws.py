"""Fws: monoclonal samples score ~1, polyclonal samples score lower."""

import numpy as np

from pf_cnv.fws import compute_fws, load_exclude_regions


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
    p = tmp_path / "call_regions.tsv"
    p.write_text("gene\tgene_id\tchrom\tgene_start\tgene_end\tstrand\tcall_start\tcall_end\tprovenance\n"
                 "CRT\tX\tPf3D7_07_v3\t403222\t406317\t+\t401883\t442800\tnote\n")
    excl = load_exclude_regions(p)
    assert excl["Pf3D7_07_v3"] == [(401883, 442800)]
