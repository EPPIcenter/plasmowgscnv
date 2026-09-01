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
SIDECAR = HET_SIDECAR["hrp3"][0]        # "chr11dup"
TOKEN = HET_SIDECAR["hrp3"][1]          # "hetblock_chr11_divergence"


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
    # `genes` comes from call_regions.tsv, which does NOT contain the sidecar region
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
