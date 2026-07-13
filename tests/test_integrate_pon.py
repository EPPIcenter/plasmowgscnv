"""integrate truth-table classes + pon recurrence filter."""

from pf_cnv.integrate import concordance
from pf_cnv.pon import merge_loci, score


def test_truth_table_classes():
    # cov, het, faceaway
    assert concordance(1, True, 1, "dup")[:2] == ("concordant_divergent_dup", "amplification")
    assert concordance(1, False, 1, "dup")[:2] == ("dup_identical_copies", "amplification")
    assert concordance(1, True, 0, "dup")[1] == "amplification"          # repeat-embedded junction
    assert concordance(0, True, 0, "dup")[:2] == ("collapsed_paralog_or_mismapping", "no_call")
    assert concordance(0, False, 1, "dup")[:2] == ("chimera_artifact", "no_call")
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
