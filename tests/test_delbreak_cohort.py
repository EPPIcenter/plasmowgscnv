"""Cohort-relative chr11 rescoring (pf_cnv.delbreak_cohort).

Grounded in matched lab-strain pairs: the same HB3 DNA gives a chr11 ratio of 1.737 as WGS and
0.82 as sWGA, so an absolute `dup_frac` of 1.5 confirms the first and misses the second even
though both carry the duplication. Relative to its own prep group, the sWGA value is still high.
"""

from pf_cnv.delbreak_cohort import cohort_reference, rescore


def _row(sample, *, delr, c11, cov=1.0, status="no_deletion", gene="hrp3"):
    return {"sample": sample, "gene": gene, "deletion_present": "False", "deletion_type": "",
            "chr13_del_ratio": str(delr), "chr11_dup_ratio": str(c11),
            "chr11_covered_frac": str(cov), "call_status": status, "breakpoint_region": ""}


def _swga_cohort():
    # intact sWGA samples sit near 0.5 because sWGA attenuates the whole window
    rows = [_row(f"intact{i}", delr=0.9, c11=0.5) for i in range(5)]
    # a true 13-11++ carrier: hrp3 gone, chr11 elevated for its prep but under the WGS threshold
    rows.append(_row("carrier", delr=0.002, c11=0.82, status="indeterminate_no_mechanism"))
    groups = {r["sample"]: "swga" for r in rows}
    return rows, groups


def test_cohort_reference_excludes_carriers():
    rows, groups = _swga_cohort()
    ref = cohort_reference(rows, groups, "hrp3", "chr11_dup_ratio", "chr11_covered_frac", 0.5, 0.15)
    # carrier (del_ratio 0.002) must not contribute to the one-copy reference
    assert ref["swga"] == 0.5


def test_rescore_rescues_the_swga_carrier():
    rows, groups = _swga_cohort()
    ref = cohort_reference(rows, groups, "hrp3", "chr11_dup_ratio", "chr11_covered_frac", 0.5, 0.15)
    out = rescore(rows, groups, ref, rel_dup_frac=1.5, min_covered_frac=0.5,
                  del_frac=0.15, paralog_label="P")
    carrier = [r for r in out if r["sample"] == "carrier"][0]
    assert carrier["rescored"] == "1"
    assert carrier["call_status"] == "deletion"
    assert carrier["deletion_type"] == "Chromosome 11 recombination"
    assert float(carrier["chr11_rel_ratio"]) == 1.64  # 0.82 / 0.5
    # intact samples stay negative
    assert all(r["rescored"] == "0" for r in out if r["sample"] != "carrier")


def test_rescore_will_not_rescue_a_gappy_window():
    """A window that failed the coverage guard has ratio 0 and must stay indeterminate."""
    rows, groups = _swga_cohort()
    rows.append(_row("gappy", delr=0.002, c11=0.0, cov=0.1, status="indeterminate_no_mechanism"))
    groups["gappy"] = "swga"
    ref = cohort_reference(rows, groups, "hrp3", "chr11_dup_ratio", "chr11_covered_frac", 0.5, 0.15)
    out = rescore(rows, groups, ref, rel_dup_frac=1.5, min_covered_frac=0.5,
                  del_frac=0.15, paralog_label="P")
    gappy = [r for r in out if r["sample"] == "gappy"][0]
    assert gappy["rescored"] == "0" and gappy["call_status"] == "indeterminate_no_mechanism"


def test_rescore_never_demotes_a_confirmed_call():
    rows, groups = _swga_cohort()
    rows.append(_row("confirmed", delr=0.001, c11=0.1, status="deletion"))
    groups["confirmed"] = "swga"
    ref = cohort_reference(rows, groups, "hrp3", "chr11_dup_ratio", "chr11_covered_frac", 0.5, 0.15)
    out = rescore(rows, groups, ref, rel_dup_frac=1.5, min_covered_frac=0.5,
                  del_frac=0.15, paralog_label="P")
    c = [r for r in out if r["sample"] == "confirmed"][0]
    assert c["call_status"] == "deletion" and c["rescored"] == "0"
