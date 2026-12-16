"""integrate truth-table classes + pon recurrence filter."""

from pf_cnv.integrate import concordance, integrate
from pf_cnv.pon import merge_loci, score


def test_naivecov_line_requires_covers_gene():
    # naivecov supports an amplification only when its dup block COVERS the gene, not merely that it
    # was the longest block somewhere in the wide call window.
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 0, "call_type": "dup", "region_dcr": ""}}  # gCNV silent -> isolates nc
    base = {"call": "dup", "in_call_region": True, "block_median_ratio": "2.0"}
    off = {("S", "CRT"): {**base, "covers_gene": False}}
    on = {("S", "CRT"): {**base, "covers_gene": True}}
    r_off = next(r for r in integrate(gt, {}, {}, off, {}, genes, 0.025, 40))
    r_on = next(r for r in integrate(gt, {}, {}, on, {}, genes, 0.025, 40))
    assert r_off["n_supporting_lines"] == 0 and r_off["naivecov_covers_gene"] == "False"
    assert r_on["n_supporting_lines"] == 1 and r_on["naivecov_covers_gene"] == "True"


def test_naivecov_del_line_requires_covers_gene():
    # For a deletion locus, a naivecov del block covering the gene is a coverage line: it counts
    # toward n_supporting_lines and yields deletion_coverage_no_breakpoint (still no_call without a
    # confirmed breakpoint). An off-gene del block does not count.
    genes = ["hrp3"]
    gt = {("S", "hrp3"): {"gt": 0, "call_type": "del", "region_dcr": ""}}
    base = {"call": "del", "in_call_region": True, "block_median_ratio": "0.05"}
    off = {("S", "hrp3"): {**base, "covers_gene": False}}
    on = {("S", "hrp3"): {**base, "covers_gene": True}}
    r_off = next(r for r in integrate(gt, {}, {}, off, {}, genes, 0.025, 40))
    r_on = next(r for r in integrate(gt, {}, {}, on, {}, genes, 0.025, 40))
    assert r_off["n_supporting_lines"] == 0 and r_off["concordance_class"] == "no_deletion"
    assert r_on["n_supporting_lines"] == 1 and r_on["concordance_class"] == "deletion_coverage_no_breakpoint"
    assert r_on["final_call"] == "no_call"  # coverage alone is not a deletion without a breakpoint


def test_truth_table_classes():
    # cov, het, faceaway
    assert concordance(1, True, 1, "dup")[:2] == ("concordant_divergent_dup", "amplification")
    assert concordance(1, False, 1, "dup")[:2] == ("dup_identical_copies", "amplification")
    assert concordance(1, True, 0, "dup")[1] == "amplification"          # repeat-embedded junction
    # `hb=True` now means het CO-LOCATED with coverage; with cov=0 that co-location is a naivecov
    # dup at the gene, so this is het+naivecov, a low-confidence amplification (not the old het-only).
    assert concordance(0, True, 0, "dup")[:2] == ("het_naivecov_colocated_dup", "amplification")
    assert concordance(0, False, 1, "dup")[:2] == ("faceaway_only", "amplification_tentative")
    assert concordance(0, False, 0, "dup")[:2] == ("no_evidence", "no_call")


def test_polyclonal_het_not_counted():
    # het passed as None (polyclonal) must not contribute -> coverage-only stays tentative
    cls, final, conf = concordance(1, None, 0, "dup")
    assert final == "amplification_tentative" and cls == "coverage_only"


def test_pon_flags_recurrent_locus():
    # a spurious block at ~610 kb present in 8/10 samples -> artifact; a real dup in 2/10 -> not
    feats = []
    for i in range(8):
        feats.append((f"s{i}", "Pf3D7_07_v3", 610000, 640000, "naivecov"))
    for i in range(2):
        feats.append((f"p{i}", "Pf3D7_07_v3", 402000, 425000, "naivecov"))
    loci = merge_loci(feats)
    rows = {(r["start"]): r for r in score(loci, total_samples=10, threshold=0.5)}
    art = [r for r in score(loci, 10, 0.5) if r["artifact"]]
    assert len(art) == 1 and art[0]["start"] == 610000       # recurrent noise blacklisted
    assert all(not r["artifact"] for r in score(loci, 10, 0.5) if r["start"] == 402000)
