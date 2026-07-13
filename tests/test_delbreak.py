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
