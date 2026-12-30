"""chr11 divergence as sidecar evidence for hrp3 (HET_SIDECAR).

The 13-11++ mechanism deletes hrp3 on chr13 and duplicates a chr11 segment. Where a cross has put a
divergent chr11 opposite the chimera, the two copies carry het SNPs -- a COVERAGE-INDEPENDENT read on
the duplication half of the mechanism, which is what makes it worth having on sWGA, where delbreak's
chr11 ratio collapses (matched lab-strain pairs: 1.737 -> 0.82) and goes indeterminate.

Sensitivity is low by construction: on the eLife 2024 Pattern-1 set only 21/110 carriers (19%) have
divergent copies. So it lifts confidence and never decides.
"""

from pf_cnv.integrate import HET_SIDECAR, evidence_rows, integrate, sidecar_het_supports

GENES = ["hrp3"]
SIDECAR, TOKEN = HET_SIDECAR["hrp3"][0]   # ("chr11dup", "hetblock_chr11_divergence")


def _het(blocks, monoclonal="True"):
    return {"present": bool(blocks), "monoclonal": monoclonal, "fws": "0.98",
            "median_vaf": "0.50", "block_start": "", "block_end": "", "blocks": blocks}


def _indeterminate():
    return {("S", "hrp3"): {"deletion_present": True, "deletion_type": "",
                            "call_status": "indeterminate (no mechanism)", "breakpoint_region": ""}}


def test_sidecar_lifts_an_indeterminate_hrp3_and_itemizes_itself():
    het = {("S", SIDECAR): _het([(1940000, 1990000, 40)])}
    row = next(iter(integrate({}, het, {}, {}, _indeterminate(), GENES, 0.025, 40)))
    assert row["final_call"] == "deletion_tentative"     # still tentative -- it lifts, not decides
    assert row["confidence"] == "moderate"               # ...but no longer low
    assert TOKEN in row["call_source"].split("+")
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev[TOKEN]["call"] == 1
    assert "blocks=1" in ev[TOKEN]["detail"]


def test_without_the_sidecar_the_same_row_stays_low():
    row = next(iter(integrate({}, {}, {}, {}, _indeterminate(), GENES, 0.025, 40)))
    assert row["final_call"] == "deletion_tentative" and row["confidence"] == "low"
    assert TOKEN not in row["call_source"]
    assert TOKEN not in {e["line"] for e in evidence_rows(row)}


def test_polyclonal_sidecar_is_not_interpretable():
    # ~0.5-VAF sites in a mixed infection are strains, not copies
    het = {("S", SIDECAR): _het([(1940000, 1990000, 40)], monoclonal="False")}
    row = next(iter(integrate({}, het, {}, {}, _indeterminate(), GENES, 0.025, 40)))
    assert row["confidence"] == "low" and TOKEN not in row["call_source"]
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev[TOKEN]["call"] == "NA"        # abstention, reported -- not a disagreement


def test_no_qualifying_block_reports_against_rather_than_silence():
    het = {("S", SIDECAR): _het([])}
    row = next(iter(integrate({}, het, {}, {}, _indeterminate(), GENES, 0.025, 40)))
    assert row["confidence"] == "low"
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev[TOKEN]["call"] == 0


def test_sidecar_never_becomes_a_row_of_its_own():
    # `genes` comes from call_regions.onebased.tsv, which does NOT contain the sidecar region
    het = {("S", SIDECAR): _het([(1940000, 1990000, 40)])}
    rows = integrate({}, het, {}, {}, _indeterminate(), GENES, 0.025, 40)
    assert {r["gene"] for r in rows} == {"hrp3"}


def test_sidecar_does_not_touch_a_confirmed_call_or_other_loci():
    het = {("S", SIDECAR): _het([(1940000, 1990000, 40)])}
    db = {("S", "hrp3"): {"deletion_present": True,
                          "deletion_type": "Chromosome 11 recombination",
                          "call_status": "called", "breakpoint_region": ""}}
    row = next(r for r in integrate({}, het, {}, {}, db, GENES, 0.025, 40) if r["gene"] == "hrp3")
    assert row["final_call"] == "deletion" and row["confidence"] == "high"
    # hrp2 has no sidecar mapping at all
    hrp2 = next(r for r in integrate({}, het, {}, {}, {}, ["hrp2"], 0.025, 40))
    assert hrp2["sidecar_region"] == "" and TOKEN not in {e["line"] for e in evidence_rows(hrp2)}


def test_sidecar_het_supports_predicate():
    assert sidecar_het_supports(_het([(1, 2, 5)])) is True
    assert sidecar_het_supports(_het([])) is False
    assert sidecar_het_supports(_het([(1, 2, 5)], monoclonal="False")) is False
    assert sidecar_het_supports(None) is False
    # unknown monoclonality is not a veto -- same as the primary het path
    assert sidecar_het_supports(_het([(1, 2, 5)], monoclonal="unknown")) is True


# --------------------------------------------------------------------------- #
# covscan reading the SAME add-on region: pooled z over the duplicated span
# --------------------------------------------------------------------------- #
from pf_cnv.integrate import COVSCAN_SIDECAR, sidecar_covscan_supports

CS_REGION, CS_TOKEN, _CS_DIR = COVSCAN_SIDECAR["hrp3"][0]


def _cs(call="dup", qc="pass", weight="1.0", segment_call=""):
    return {"call": call, "segment_call": segment_call, "covscan_qc": qc,
            "null_weight": weight, "null_quality": "full", "null_source": "own",
            "z": "8.8", "cn_est": "1.90"}


def test_covscan_sidecar_lifts_and_itemizes():
    cs = {("S", CS_REGION): _cs()}
    row = next(iter(integrate({}, {}, {}, {}, _indeterminate(), GENES, 0.025, 40, covscan=cs)))
    assert row["final_call"] == "deletion_tentative" and row["confidence"] == "moderate"
    assert CS_TOKEN in row["call_source"].split("+")
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev[CS_TOKEN]["call"] == 1 and ev[CS_TOKEN]["value"] == "8.8"
    assert "cn~1.90" in ev[CS_TOKEN]["detail"]


def test_covscan_sidecar_abstains_when_its_own_qc_fails():
    # noisy sample -> covscan is not admissible: NA, not a vote against
    cs = {("S", CS_REGION): _cs(qc="noisy")}
    row = next(iter(integrate({}, {}, {}, {}, _indeterminate(), GENES, 0.025, 40, covscan=cs)))
    assert row["confidence"] == "low" and CS_TOKEN not in row["call_source"]
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev[CS_TOKEN]["call"] == "NA"


def test_covscan_sidecar_wrong_direction_is_not_support():
    cs = {("S", CS_REGION): _cs(call="del")}
    row = next(iter(integrate({}, {}, {}, {}, _indeterminate(), GENES, 0.025, 40, covscan=cs)))
    assert CS_TOKEN not in row["call_source"]
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev[CS_TOKEN]["call"] == 0


def test_the_two_sidecars_are_independent_lines():
    # het (coverage-independent) and covscan (coverage) on the SAME region, both itemized
    het = {("S", SIDECAR): _het([(1940000, 1990000, 40)])}
    cs = {("S", CS_REGION): _cs()}
    row = next(iter(integrate({}, het, {}, {}, _indeterminate(), GENES, 0.025, 40, covscan=cs)))
    toks = row["call_source"].split("+")
    assert TOKEN in toks and CS_TOKEN in toks
    assert row["n_supporting_lines"] >= 2


def test_sidecar_covscan_supports_predicate():
    assert sidecar_covscan_supports(_cs(), "dup") is True
    assert sidecar_covscan_supports(_cs(call="no_call"), "dup") is False
    assert sidecar_covscan_supports(_cs(call="no_call", segment_call="dup"), "dup") is True
    assert sidecar_covscan_supports(_cs(qc="noisy"), "dup") is False
    assert sidecar_covscan_supports(_cs(weight="0.2"), "dup") is False
    assert sidecar_covscan_supports(None, "dup") is False


# --------------------------------------------------------------------------- #
# the chr05/chr07 rearrangement row (an add-on locus that EMITS A CALL)
# --------------------------------------------------------------------------- #
RR_GENE = "chr05_chr07_rearrangement"


def _rrna(rtype="Chromosome 5/7 recombination", status="called", del_ratio="0.003",
          dup_ratio="2.212", tare1="20"):
    return {("S", RR_GENE): {
        "present": bool(rtype), "type": rtype, "call_status": status,
        "breakpoint_region": "Pf3D7_07_v3:1090384-1118221 duplicated, TARE1 cap",
        "chr05_del_ratio": del_ratio, "chr07_dup_ratio": dup_ratio,
        "chr07_dup_end": "1118221", "chr07_extent_source": "catalogued",
        "tare1_reads": tare1, "subtelomere_covered": True}}


def test_rearrangement_emits_its_own_call_row():
    rows = integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40, delbreak_rrna=_rrna())
    row = next(iter(rows))
    assert row["call_type"] == "rearrangement" and row["final_call"] == "rearrangement"
    assert row["confidence"] == "high"
    assert row["call_source"].split("+") == ["delbreak_rrna_chr05_depletion",
                                             "delbreak_rrna_chr07_duplication",
                                             "tare1_telomere_healing"]


def test_untested_rearrangement_gets_no_row():
    """No caller result means not tested. Side evidence alone must not produce a confident no_call."""
    het = {("S", "chr07dup"): _het([]), ("S", "MDR1"): _het([])}
    genes = ["MDR1", RR_GENE]
    rows = integrate({}, het, {}, {}, {}, genes, 0.025, 40, addon_genes=[RR_GENE])
    assert [r["gene"] for r in rows] == ["MDR1"]


def test_only_the_samples_the_rearrangement_caller_tested_get_a_row():
    het = {("S", "MDR1"): _het([]), ("T", "MDR1"): _het([])}
    rows = integrate({}, het, {}, {}, {}, ["MDR1", RR_GENE], 0.025, 40,
                     delbreak_rrna=_rrna(), addon_genes=[RR_GENE])
    assert [(r["sample"], r["gene"]) for r in rows] == [("S", "MDR1"), ("S", RR_GENE), ("T", "MDR1")]


def test_evidence_tokens_match_call_source_exactly():
    """The file's contract: every call=1 line has a matching call_source token, and no line
    carries a name that appears in no call_source. A rearrangement row must NOT emit delbreak's."""
    row = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40, delbreak_rrna=_rrna())))
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert "delbreak_coverage_pattern" not in ev and "delbreak_breakpoint" not in ev
    assert set(row["call_source"].split("+")) == {k for k, e in ev.items() if e["call"] == 1}
    assert ev["delbreak_rrna_chr07_duplication"]["value"] == "2.212"
    assert "1118221" in ev["delbreak_rrna_chr07_duplication"]["detail"]


def test_minimal_duplication_is_called_but_only_moderate():
    rows = integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                     delbreak_rrna=_rrna(rtype="Chromosome 5/7 recombination (minimal duplication)",
                                         dup_ratio="0.0"))
    row = next(iter(rows))
    assert row["final_call"] == "rearrangement" and row["confidence"] == "moderate"
    assert "tare1_telomere_healing" in row["call_source"]


def test_ambiguous_and_indeterminate_do_not_become_calls():
    for status, expect in (("ambiguous (chr07 segment depleted AND TARE1 present -- contradictory)",
                            "no_call"),
                           ("indeterminate (chr05 depleted, no chr07 mechanism)",
                            "rearrangement_tentative")):
        rows = integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                         delbreak_rrna=_rrna(rtype="", status=status, dup_ratio="0.0", tare1="0"))
        assert next(iter(rows))["final_call"] == expect, status


def test_rearrangement_row_takes_covscan_on_BOTH_arms():
    """chr05/chr07 corroborates from two regions. On run A, in a cluster whose null was not
    carrier-dominated, the chr05 deletion read z -17 to -47 -- stronger than the chr11 arm ever gave
    hrp3 -- while reading 0.10 in the 91%-carrier cluster. delbreak_rrna is immune to that (own local
    baseline), so these lines add genuinely independent coverage evidence."""
    cs = {("S", "chr05del"): _cs(call="del"), ("S", "chr07dup"): _cs(call="dup")}
    row = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                              delbreak_rrna=_rrna(), covscan=cs)))
    toks = row["call_source"].split("+")
    assert "covscan_chr05_depletion" in toks and "covscan_chr07_elevation" in toks
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev["covscan_chr05_depletion"]["call"] == 1


def test_wrong_direction_on_an_arm_is_not_corroboration():
    cs = {("S", "chr05del"): _cs(call="dup"), ("S", "chr07dup"): _cs(call="del")}
    row = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                              delbreak_rrna=_rrna(), covscan=cs)))
    assert "covscan_chr05_depletion" not in row["call_source"]
    assert "covscan_chr07_elevation" not in row["call_source"]


def test_a_corroborated_tentative_is_lifted_but_never_decided():
    cs = {("S", "chr05del"): _cs(call="del")}
    ind = _rrna(rtype="", status="indeterminate (chr05 depleted, no chr07 mechanism)",
                dup_ratio="0.0", tare1="0")
    row = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                              delbreak_rrna=ind, covscan=cs)))
    assert row["final_call"] == "rearrangement_tentative", "corroboration must not decide"
    assert row["confidence"] == "moderate", "but it should lift"


def test_a_duplication_without_a_tare1_cap_is_downgraded_not_withdrawn():
    """TARE1 marks the healed end of the duplication, so a call without a cap rests on the coverage
    shape alone -- which a degraded subtelomere imitates. Cap detection is imperfect and uncapped
    carriers are real, so the call stands at lower confidence rather than being withdrawn."""
    capped = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                                 delbreak_rrna=_rrna(tare1="20"))))
    bare = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                               delbreak_rrna=_rrna(tare1="0"))))
    assert capped["confidence"] == "high" and capped["concordance_class"] == "rearrangement_duplication"
    assert bare["final_call"] == "rearrangement", "still a call -- uncapped carriers are real"
    assert bare["confidence"] == "moderate"
    assert bare["concordance_class"] == "rearrangement_duplication_no_cap"


# --------------------------------------------------------------------------- #
# non-tandem transposition: MDR1 <- hrp3's "Chromosome 5 recombination"
# --------------------------------------------------------------------------- #
def _mdr1(cov_gt=1, region_dcr="1.98"):
    """A coverage-supported MDR1 dup with NO tandem junction -- the coverage_only shape."""
    return {("S", "MDR1"): {"gt": cov_gt, "call_type": "dup", "region_dcr": region_dcr,
                            "coverage_method": "segment", "cov_start": 950000, "cov_end": 980000,
                            "coverage_qc": "pass"}}


def _hrp3_chr5():
    return {("S", "hrp3"): {"deletion_present": True,
                            "deletion_type": "Chromosome 5 recombination",
                            "call_status": "called",
                            "breakpoint_region": "Pf3D7_13_v3:2835587 -> Pf3D7_05_v3:979203"}}


def test_a_placed_transposition_lifts_a_coverage_only_mdr1_dup():
    """The moved chr05 block CONTAINS MDR1, so hrp3's junction is MDR1's breakpoint evidence.

    Without it the row is coverage_only/tentative for want of a breakpoint line -- which was sitting
    on the hrp3 row in the same run.
    """
    from pf_cnv.integrate import integrate
    bare = next(r for r in integrate(_mdr1(), {}, {}, {}, {}, ["MDR1"], 0.025, 40))
    lifted = next(r for r in integrate(_mdr1(), {}, {}, {}, _hrp3_chr5(), ["MDR1"], 0.025, 40))
    assert bare["concordance_class"] == "coverage_only"
    assert bare["final_call"] == "amplification_tentative" and bare["confidence"] == "low"
    assert lifted["concordance_class"] == "transposition_dup"
    assert lifted["final_call"] == "amplification" and lifted["confidence"] == "moderate"
    assert "delbreak_chr5_transposition" in lifted["call_source"]


def test_the_structure_is_named_not_folded_into_the_tandem_vocabulary():
    from pf_cnv.integrate import integrate
    r = next(iter(integrate(_mdr1(), {}, {}, {}, _hrp3_chr5(), ["MDR1"], 0.025, 40)))
    assert "transposition" in r["amplification_type"] and "hrp3" in r["amplification_type"]


def test_a_transposition_junction_never_calls_a_dup_on_its_own():
    """It LIFTS, it does not DECIDE: the junction says the block moved, but with no elevation at
    MDR1 there is nothing here to call -- otherwise one locus's evidence would create another's."""
    from pf_cnv.integrate import integrate
    r = next(iter(integrate(_mdr1(cov_gt=0, region_dcr="1.01"), {}, {}, {}, _hrp3_chr5(),
                            ["MDR1"], 0.025, 40)))
    assert not r["final_call"].startswith("amplification")


def test_the_hrp3_row_must_carry_the_CONFIRMED_mechanism_not_just_depletion():
    from pf_cnv.integrate import integrate
    other = {("S", "hrp3"): {"deletion_present": True, "deletion_type": "Telomere healing",
                             "call_status": "called", "breakpoint_region": ""}}
    r = next(iter(integrate(_mdr1(), {}, {}, {}, other, ["MDR1"], 0.025, 40)))
    assert r["concordance_class"] == "coverage_only", "a different mechanism moves no chr05 block"


def test_the_evidence_line_is_emitted_as_zero_when_looked_for_and_absent():
    """Contract: a line that was evaluated reports call=0, not silence -- so a reader can tell
    'mechanism absent' from 'never checked'."""
    from pf_cnv.integrate import integrate, evidence_rows
    absent = {("S", "hrp3"): {"deletion_present": False, "deletion_type": "", "call_status": "called",
                              "breakpoint_region": ""}}
    r = next(iter(integrate(_mdr1(), {}, {}, {}, absent, ["MDR1"], 0.025, 40)))
    lines = {e["line"]: e for e in evidence_rows(r)}
    assert lines["delbreak_chr5_transposition"]["call"] == 0
    # and it is genuinely silent when delbreak never ran at all
    r2 = next(iter(integrate(_mdr1(), {}, {}, {}, {}, ["MDR1"], 0.025, 40)))
    assert "delbreak_chr5_transposition" not in {e["line"] for e in evidence_rows(r2)}


def test_a_tandem_array_and_a_transposition_are_BOTH_reported():
    """They are independent events found by different lines, and a sample can carry both -- so
    neither may overwrite the other in amplification_type."""
    from pf_cnv.integrate import integrate
    gt = _mdr1()
    gt[("S", "MDR1")].update({"coverage_method": "segment+amplicon",
                              "amplicon_ef": "0.95",
                              "amplicon_top_structure": "PfMDR1_dup_28"})
    r = next(iter(integrate(gt, {}, {}, {}, _hrp3_chr5(), ["MDR1"], 0.025, 40)))
    assert "PfMDR1_dup_28" in r["amplification_type"], "the tandem structure must survive"
    assert "transposition" in r["amplification_type"], "and so must the transposition"


def test_the_transposition_label_stands_alone_when_no_amplicon_was_scored():
    from pf_cnv.integrate import integrate
    r = next(iter(integrate(_mdr1(), {}, {}, {}, _hrp3_chr5(), ["MDR1"], 0.025, 40)))
    assert r["amplification_type"] == "transposition from hrp3 (Chromosome 5 recombination)"


def test_a_missing_tare1_cap_on_an_uneven_library_is_labelled_unobservable():
    """sWGA destroys the TARE1 signal, so "no cap" there means the mechanism could not be SEEN --
    a different statement from "the mechanism is absent". Confidence is the same; the class says
    which, so a later recalibration knows which rows to revisit."""
    from pf_cnv.integrate import integrate
    cs_uni = {("S", "chr05_chr07_rearrangement"): {"coverage_class": "uniform"}}
    cs_swga = {("S", "chr05_chr07_rearrangement"): {"coverage_class": "swga_like"}}
    uni = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                              delbreak_rrna=_rrna(tare1="0"), covscan=cs_uni)))
    swga = next(iter(integrate({}, {}, {}, {}, {}, [RR_GENE], 0.025, 40,
                               delbreak_rrna=_rrna(tare1="0"), covscan=cs_swga)))
    assert uni["concordance_class"] == "rearrangement_duplication_no_cap"
    assert swga["concordance_class"] == "rearrangement_duplication_cap_unobservable"
    assert uni["confidence"] == swga["confidence"] == "moderate"
    assert uni["final_call"] == swga["final_call"] == "rearrangement"
