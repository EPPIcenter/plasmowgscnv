"""covscan's contribution to integrate: two lines, a self-reported QC gate, and `ambiguous`.

covscan mirrors gCNV's shape -- a QC tier, a targeted footprint score (cf. dcr_amplicon_elevation)
and an unsupervised segment (cf. gcnv_hmm_segment) -- but unlike every other line it self-reports
whether it should be believed, which the Uganda CRT work showed is not optional.
"""

from pf_cnv.integrate import (covscan_rescued, covscan_usable, evidence_rows,
                              integrate)

GENES = ["MDR1"]


def _cs(**kw):
    base = {"call": "dup", "z": "8.0", "cn_est": "2.4", "footprint_id": "PfMDR1_dup_5",
            "segment_call": "dup", "segment_z": "7.1", "segment_start": "950000",
            "segment_end": "970000", "covscan_qc": "pass", "null_quality": "full",
            "null_weight": "1.0"}
    base.update(kw)
    return {("S", "MDR1"): base}


def _row(covscan, gt=None, fa=None):
    return next(iter(integrate(gt or {}, {}, fa or {}, {}, {}, GENES, 0.025, 40,
                               covscan=covscan)))


# gCNV segment + everted pairs -> ("dup_identical_copies", amplification, HIGH), so the
# unconfirmed-by-covscan downgrade has somewhere to fall from. A coverage-only gCNV dup is
# already "low" and cannot demonstrate a downgrade.
_GT_HIGH = {("S", "MDR1"): {"gt": 1, "call_type": "dup", "region_dcr": "2.4",
                            "call_source": "segment", "coverage_qc": "pass"}}
_FA_HIGH = {("S", "MDR1"): {"call": 1, "proportion": 0.08, "breakpoint_id": "bp1"}}


def test_covscan_usable_requires_both_tiers():
    assert covscan_usable({"covscan_qc": "pass", "null_quality": "full"})
    assert covscan_usable({"covscan_qc": "marginal", "null_quality": "full"})
    assert not covscan_usable({"covscan_qc": "noisy", "null_quality": "full"})
    assert not covscan_usable({"covscan_qc": "pass", "null_quality": "provisional"})
    assert covscan_usable({"covscan_qc": "pass", "null_weight": "0.85"})
    assert not covscan_usable(None)


def test_both_covscan_lines_become_distinct_source_tokens():
    gt = {("S", "MDR1"): {"gt": 1, "call_type": "dup", "region_dcr": "2.4",
                          "call_source": "segment", "coverage_qc": "pass"}}
    r = _row(_cs(), gt)
    assert "covscan_footprint_elevation" in r["call_source"]
    assert "covscan_segment" in r["call_source"]
    # itemized, so each token is its own supporting line
    assert r["n_supporting_lines"] == len(r["call_source"].split("+"))


def test_noisy_sample_abstains_rather_than_disagreeing():
    """A sample covscan cannot speak about must report NA, not 0 -- silence is not dissent."""
    gt = {("S", "MDR1"): {"gt": 1, "call_type": "dup", "region_dcr": "2.4",
                          "call_source": "segment", "coverage_qc": "pass"}}
    r = _row(_cs(covscan_qc="noisy"), gt)
    assert "covscan" not in r["call_source"]
    ev = {e["line"]: e["call"] for e in evidence_rows(r)}
    assert ev["covscan_footprint_elevation"] == "NA"
    assert ev["covscan_segment"] == "NA"


def test_ambiguous_blocks_only_the_footprint_line():
    """`ambiguous` is a verdict on the footprint aggregate: it must not read as a confident
    negative, and it must not silence the independent segment scan."""
    gt = {("S", "MDR1"): {"gt": 1, "call_type": "dup", "region_dcr": "2.4",
                          "call_source": "segment", "coverage_qc": "pass"}}
    r = _row(_cs(call="ambiguous"), gt)
    assert "covscan_footprint_elevation" not in r["call_source"]
    assert "covscan_segment" in r["call_source"]
    ev = {e["line"]: e["call"] for e in evidence_rows(r)}
    assert ev["covscan_footprint_elevation"] == "NA"
    assert ev["covscan_segment"] == 1


def test_ambiguous_with_segment_is_a_standalone_tentative_call():
    r = _row(_cs(call="ambiguous"))
    assert r["final_call"] == "amplification_tentative"
    assert r["confidence"] == "low"               # one line, not two
    assert r["call_source"] == "covscan_segment"
    assert _row(_cs(call="ambiguous", covscan_qc="noisy"))["final_call"] == "no_call"


def test_ambiguous_low_copy_segment_is_not_admitted():
    r = _row(_cs(call="ambiguous", cn_est="1.14"))
    assert r["final_call"] == "no_call"
    assert "covscan" not in r["call_source"]
    assert {e["line"]: e["call"] for e in evidence_rows(r)}["covscan_segment"] == "NA"
    # the guard applies only beside an ambiguous footprint
    assert "covscan_segment" in _row(_cs(call="no_call", cn_est="1.14"))["call_source"]


def test_a_covscan_verdict_pointing_the_other_way_is_a_zero_not_a_token():
    gt = {("S", "MDR1"): {"gt": 1, "call_type": "dup", "region_dcr": "2.4",
                          "call_source": "segment", "coverage_qc": "pass"}}
    r = _row(_cs(call="no_call", segment_call="none"), gt)
    assert "covscan" not in r["call_source"]
    ev = {e["line"]: e["call"] for e in evidence_rows(r)}
    assert ev["covscan_footprint_elevation"] == 0
    assert ev["covscan_segment"] == 0


def test_unconfirmed_by_covscan_downgrades_a_gcnv_dup():
    """gCNV dup that covscan declines to second: 8 true / 6 false on Uganda's pass tier."""
    confirmed = _row(_cs(), _GT_HIGH, _FA_HIGH)
    unconfirmed = _row(_cs(call="no_call", segment_call="none"), _GT_HIGH, _FA_HIGH)
    order = ["low", "moderate", "high"]
    assert confirmed["confidence"] == "high"
    assert order.index(unconfirmed["confidence"]) < order.index(confirmed["confidence"])
    # it downgrades, it does not overturn -- covscan trails gCNV on recall
    assert unconfirmed["final_call"].startswith("amplification")


def test_noisy_sample_does_not_trigger_the_downgrade():
    """Abstention must not be punished the way disagreement is."""
    silent = _row(_cs(call="no_call", segment_call="none", covscan_qc="noisy"),
                  _GT_HIGH, _FA_HIGH)
    confirmed = _row(_cs(), _GT_HIGH, _FA_HIGH)
    assert silent["confidence"] == confirmed["confidence"] == "high"


def test_ambiguous_does_not_trigger_the_downgrade_either():
    blocked = _row(_cs(call="ambiguous", segment_call="none"), _GT_HIGH, _FA_HIGH)
    assert blocked["confidence"] == "high"


def test_covscan_standalone_calls_tentatively_when_gcnv_has_no_data():
    r = _row(_cs())
    assert r["concordance_class"] == "covscan_only"
    assert r["final_call"] == "amplification_tentative"
    assert r["confidence"] == "moderate"          # both lines agree
    one = _row(_cs(segment_call="none"))
    assert one["final_call"] == "amplification_tentative"
    assert one["confidence"] == "low"             # only the footprint line


def test_covscan_standalone_stays_silent_when_inadmissible():
    assert _row(_cs(covscan_qc="noisy"))["final_call"] == "no_call"
    assert _row(_cs(null_weight="0.3"))["final_call"] == "no_call"
    # the TIER alone no longer silences a group with enough reference samples -- that bar is
    # unreachable for sWGA, which is the whole reason the gate moved to the weight
    assert _row(_cs(null_quality="provisional", null_weight="0.9"))["final_call"] \
        == "amplification_tentative"


def test_no_footprint_region_still_carries_the_segment_line():
    """K13/hrp2/hrp3 have no catalogued footprint; the segment line must still reach evidence."""
    r = _row(_cs(call="no_footprint", z="", cn_est="", footprint_id=""))
    lines = {e["line"] for e in evidence_rows(r)}
    assert "covscan_segment" in lines
    assert "covscan_footprint_elevation" not in lines   # abstains, no row at all


# --- deletions -----------------------------------------------------------------------------

DEL_GENES = ["hrp3"]


def _dcs(**kw):
    base = {"call": "no_footprint", "z": "", "cn_est": "", "footprint_id": "",
            "segment_call": "del", "segment_z": "-9.4", "segment_start": "2830000",
            "segment_end": "2844785", "covscan_qc": "pass", "null_quality": "full",
            "null_weight": "1.0"}
    base.update(kw)
    return {("S", "hrp3"): base}


def _drow(covscan, gt=None, delbreak=None):
    return next(iter(integrate(gt or {}, {}, {}, {}, delbreak or {}, DEL_GENES,
                               0.025, 40, covscan=covscan)))


def test_covscan_deletion_joins_the_coverage_clause():
    r = _drow(_dcs())
    assert "covscan_segment" in r["call_source"]
    assert r["concordance_class"] == "deletion_coverage_no_breakpoint"
    # a coverage line can never confirm a deletion on its own -- that needs a breakpoint
    assert r["final_call"] == "no_call"


def test_covscan_deletion_cannot_manufacture_a_call_even_when_wrong():
    """hrp2's deletion line runs PPV 22%; every branch covscan can reach must resolve to no_call."""
    for seg in ("del", "none"):
        r = _drow(_dcs(segment_call=seg))
        assert r["final_call"] == "no_call"


def test_covscan_does_not_override_a_confirmed_breakpoint():
    db = {("S", "hrp3"): {"deletion_present": True, "deletion_type": "Chromosome 11 recombination",
                          "call_status": "deletion", "breakpoint_region": "bp"}}
    silent = _drow(_dcs(segment_call="none"), delbreak=db)
    assert silent["final_call"] == "deletion"        # delbreak confirmed it; covscan cannot refute
    assert silent["confidence"] == "high"


def test_a_confident_no_deletion_requires_covscan_to_have_looked():
    looked = _drow(_dcs(segment_call="none"))
    abstained = _drow(_dcs(segment_call="none", covscan_qc="noisy"))
    assert looked["concordance_class"] == "no_deletion"
    assert looked["confidence"] == "moderate"
    assert abstained["confidence"] == "low"          # abstention weakens the negative


def test_no_deletion_confidence_is_unchanged_when_covscan_was_not_run():
    """A pipeline without covscan must be bit-identical here, not silently downgraded."""
    gt = {("S", "hrp3"): {"gt": -1, "call_type": "del", "region_dcr": ""}}
    r = next(iter(integrate(gt, {}, {}, {}, {}, DEL_GENES, 0.025, 40)))
    assert r["concordance_class"] == "no_deletion"
    assert r["confidence"] == "moderate"


def test_covscan_usable_gates_on_the_continuous_null_weight():
    """The `full` tier's bar is unreachable for sWGA: those groups always fall back to covscan's
    --ref-min-n floor (50), which sits below --null-full-n (100), so they are permanently
    `provisional` however large. The global cohort's two excluded groups held 83 and 90
    reference samples -- not 100, but nowhere near 50."""
    ok = {"covscan_qc": "pass", "null_quality": "provisional", "null_weight": "0.9"}
    thin = {"covscan_qc": "pass", "null_quality": "provisional", "null_weight": "0.3"}
    assert covscan_usable(ok)          # 90 references: admissible despite the tier
    assert not covscan_usable(thin)    # 30 references: not
    # the sample tier still gates independently
    assert not covscan_usable({**ok, "covscan_qc": "noisy"})
    # threshold is tunable
    assert not covscan_usable(ok, min_null_weight=0.95)


def test_covscan_usable_falls_back_to_the_tier_for_older_tables():
    """covscan_loci.tsv written before null_weight existed must still work."""
    old_full = {"covscan_qc": "pass", "null_quality": "full"}
    old_prov = {"covscan_qc": "pass", "null_quality": "provisional"}
    assert covscan_usable(old_full)
    assert not covscan_usable(old_prov)
    # a malformed weight falls back too rather than raising
    assert covscan_usable({**old_full, "null_weight": "n/a"})


def test_indeterminate_mechanism_is_tentative_not_silence():
    """delbreak's `indeterminate_no_mechanism` holds 52% of all hrp2 true deletions on the hrp
    benchmark at 33% precision (25% at hrp3). `no_call` buried half the truth; `deletion` would
    overstate a 1-in-3. Tentative is the honest middle."""
    db = {("S", "hrp3"): {"deletion_present": False, "deletion_type": "",
                          "call_status": "indeterminate_no_mechanism", "breakpoint_region": ""}}
    r = _drow(_dcs(segment_call="none"), delbreak=db)
    assert r["concordance_class"] == "deletion_indeterminate"
    assert r["final_call"] == "deletion_tentative"
    assert r["confidence"] == "low"


def test_covscan_corroboration_lifts_an_indeterminate_deletion():
    """An admissible covscan `del` runs 67% precise inside hrp3's indeterminates against a 25%
    baseline -- enough to lift confidence, not enough to decide."""
    db = {("S", "hrp3"): {"deletion_present": False, "deletion_type": "",
                          "call_status": "indeterminate_no_mechanism", "breakpoint_region": ""}}
    lifted = _drow(_dcs(segment_call="del"), delbreak=db)
    assert lifted["final_call"] == "deletion_tentative"
    assert lifted["confidence"] == "moderate"
    # an INADMISSIBLE covscan must not lift it -- covscan abstains on all 36 hrp2 indeterminates
    silent = _drow(_dcs(segment_call="del", covscan_qc="noisy"), delbreak=db)
    assert silent["confidence"] == "low"


def test_a_confirmed_breakpoint_still_outranks_a_tentative_one():
    db_conf = {("S", "hrp3"): {"deletion_present": True,
                               "deletion_type": "Chromosome 11 recombination",
                               "call_status": "deletion", "breakpoint_region": "bp"}}
    db_ind = {("S", "hrp3"): {"deletion_present": False, "deletion_type": "",
                              "call_status": "indeterminate_no_mechanism", "breakpoint_region": ""}}
    assert _drow(_dcs(), delbreak=db_conf)["final_call"] == "deletion"
    assert _drow(_dcs(), delbreak=db_ind)["final_call"] == "deletion_tentative"


def test_covscan_rescued_predicate():
    """Only a BORROWED null earns the covscan_rescued_null token. `own:no_donor` is a small group
    that wanted a donor and found none -- its null is still its own, so it is NOT rescued."""
    assert covscan_rescued({"null_source": "rescued:cohort7:r=0.83"}) is True
    assert covscan_rescued({"null_source": "own"}) is False
    assert covscan_rescued({"null_source": "own:no_donor"}) is False
    # a loci table written before null_source existed defaults to "own"
    assert covscan_rescued({}) is False
    assert covscan_rescued(None) is False
