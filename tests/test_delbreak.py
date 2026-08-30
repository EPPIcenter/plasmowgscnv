"""delbreak: TARE1 (degenerate) detection + integrate deletion classification."""

from pf_cnv.delbreak import _TARE1, _TARE1_RC
from pf_cnv.integrate import _CONFIRMED_DEL_TYPES, integrate


def test_tare1_degenerate_motif():
    # degenerate TT(C/T)AGGG repeat with an imperfect unit -- still >= 2 good units
    seq = "TTCAGGG" "TTTAGGG" "TTCAGCG" "TTCAGGG"  # 3 good + 1 imperfect
    assert len(_TARE1.findall(seq)) >= 2
    # reverse complement strand
    rc = "CCCTAAA" "CCCTGAA"
    assert len(_TARE1_RC.findall(rc)) >= 2


def test_integrate_deletion_needs_breakpoint():
    genes = ["hrp3"]
    gt = {("S1", "hrp3"): {"gt": 1, "call_type": "del", "region_dcr": "0.0"},
          ("S2", "hrp3"): {"gt": 1, "call_type": "del", "region_dcr": "0.0"},
          ("S3", "hrp3"): {"gt": 0, "call_type": "del", "region_dcr": "1.0"}}
    # S1: coverage del + confirmed breakpoint -> deletion; S2: coverage only -> uncallable
    db = {("S1", "hrp3"): {"deletion_present": True, "deletion_type": "Chromosome 11 recombination",
                           "breakpoint_region": "within paralog"},
          ("S2", "hrp3"): {"deletion_present": True, "deletion_type": "Deletion (mechanism undetermined)",
                           "breakpoint_region": ""}}
    rows = {r["sample"]: r for r in integrate(gt, {}, {}, {}, db, genes, 0.025, 40)}
    assert rows["S1"]["final_call"] == "deletion"
    assert rows["S1"]["concordance_class"] == "Chromosome 11 recombination"
    assert rows["S2"]["final_call"] == "no_call"                      # coverage but no breakpoint
    assert rows["S2"]["concordance_class"] == "deletion_coverage_no_breakpoint"
    assert rows["S3"]["concordance_class"] == "no_deletion"


def test_confirmed_types():
    assert "Telomere healing" in _CONFIRMED_DEL_TYPES
    assert "Chromosome 5 recombination" in _CONFIRMED_DEL_TYPES


def test_amplified_ratio_rejects_a_mostly_dropped_out_window():
    """The 13-11++ false-positive mode: a window that has largely dropped out must not be
    scored as a duplication just because its few surviving bins sit near baseline.

    Reproduces the global-cohort failure -- 14 samples called "Chromosome 11 recombination"
    whose chr11 window measured 0.38x whole but whose survivors medianed above dup_frac.
    """
    from pf_cnv.delbreak import ratio_from_bins

    baseline = 100.0
    # 2 of 10 bins survive, both at ~1.7x baseline: old behaviour returned 1.7 -> a call
    gappy = [0.0] * 8 + [170.0, 175.0]
    ratio, covered = ratio_from_bins(gappy, baseline)
    assert covered == 0.2
    assert ratio == 0.0, "a 20%-covered window must not yield a duplication ratio"

    # a real duplication with some sWGA dropout still scores -- the correction it was written for
    real = [0.0, 0.0, 195.0, 200.0, 205.0, 198.0, 202.0, 210.0, 190.0, 200.0]
    ratio, covered = ratio_from_bins(real, baseline)
    assert covered == 0.8
    assert ratio > 1.5, "an 80%-covered 2x window must still be called"


def test_amplified_ratio_covered_frac_is_reported_even_when_rejected():
    from pf_cnv.delbreak import ratio_from_bins

    ratio, covered = ratio_from_bins([0.0] * 9 + [300.0], 100.0)
    assert ratio == 0.0 and covered == 0.1
