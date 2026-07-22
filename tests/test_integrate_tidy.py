"""Tidy reporting: calls/evidence/breakpoints split, copy_estimate, GCH1 array exception."""

from pf_cnv.integrate import (_copy_estimate, concat_amplicon, evidence_rows, integrate)


def test_copy_estimate_from_dcr():
    assert _copy_estimate("") == ""
    assert _copy_estimate("1.02") == "1"      # haploid normal
    assert _copy_estimate("1.9") == "2"       # dup
    assert _copy_estimate("0.05") == "0"      # deletion -> 0 copies
    assert _copy_estimate("2.7") == "3"
    assert _copy_estimate("junk") == ""


def test_final_call_kept_simple_no_array_label():
    # final_call is simple: no 'array_amplification' relabel for GCH1 anymore. Copy_estimate carries
    # the dosage; any structural hint lives in the separate amplification_type column.
    genes = ["GCH1", "CRT"]
    gt = {("S", "GCH1"): {"gt": 1, "call_type": "dup", "region_dcr": "3.1"},
          ("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "1.9"}}
    rows = {r["gene"]: r for r in integrate(gt, {}, {}, {}, {}, genes, 0.025, 40)}
    assert all(r["final_call"] != "array_amplification" for r in rows.values())
    assert rows["GCH1"]["final_call"].startswith("amplification")  # coverage-only -> tentative
    assert rows["GCH1"]["copy_estimate"] == "3"                    # dosage is the readout
    assert "amplification_type" in rows["GCH1"]


def test_evidence_rows_long_format_and_itemized_source():
    # segment + amplicon both fire -> two distinct evidence lines AND both tokens in call_source,
    # so n_supporting_lines matches the itemized provenance (not folded into one "coverage").
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "1.8",
                          "amplicon_ef": "0.97", "amplicon_top_structure": "CRT amplicon",
                          "call_source": "segment+amplicon", "coverage_qc": "pass"}}
    row = next(r for r in integrate(gt, {}, {}, {}, {}, genes, 0.025, 40))
    assert row["call_source"] == "gcnv_hmm_segment+dcr_amplicon_elevation"
    assert row["n_supporting_lines"] == 2
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev["gcnv_hmm_segment"]["call"] == 1 and ev["gcnv_hmm_segment"]["value"] == "1.8"
    assert ev["dcr_amplicon_elevation"]["call"] == 1 and "amplicon" in ev["dcr_amplicon_elevation"]["detail"].lower()
    # het/faceaway/naivecov had no data for this row -> no lines emitted
    assert "baf_het" not in ev and "naive_dcr_block" not in ev


def test_call_source_itemizes_every_contributing_line():
    # models sample 8078138369 CRT: gCNV segment+amplicon, het co-located, naivecov covers gene ->
    # call_source lists all four methods and n_supporting_lines == 4 (was 3 when coverage was folded).
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "2.02", "coverage_qc": "pass",
                         "amplicon_ef": "1.0", "amplicon_top_structure": "Uganda CRT amplicon",
                         "call_source": "segment+amplicon", "cov_start": "398000", "cov_end": "441000"}}
    het = {("S", "CRT"): {"present": True, "monoclonal": "True", "median_vaf": "0.475",
                          "block_start": "400000", "block_end": "420000"}}
    nc = {("S", "CRT"): {"call": "dup", "in_call_region": True, "covers_gene": True,
                         "block_median_ratio": "1.79", "block_start": "259000", "block_end": "277000"}}
    row = next(r for r in integrate(gt, het, {}, nc, {}, genes, 0.025, 40))
    assert row["call_source"] == "gcnv_hmm_segment+dcr_amplicon_elevation+baf_het+naive_dcr_block"
    assert row["n_supporting_lines"] == 4
    # every call_source token has a matching call=1 evidence line
    pos = {e["line"] for e in evidence_rows(row) if e["call"] == 1}
    assert set(row["call_source"].split("+")) <= pos


def test_evidence_amplicon_call_zero_when_not_source():
    # amplicon_ef present but the call did NOT come from amplicon -> the line reports call 0.
    genes = ["MDR1"]
    gt = {("S", "MDR1"): {"gt": 0, "call_type": "dup", "region_dcr": "1.0",
                          "amplicon_ef": "0.30", "call_source": "", "amplicon_top_structure": "x"}}
    row = next(r for r in integrate(gt, {}, {}, {}, {}, genes, 0.025, 40))
    amp = next(e for e in evidence_rows(row) if e["line"] == "dcr_amplicon_elevation")
    assert amp["call"] == 0 and amp["value"] == "0.30"


def test_het_only_without_coverage_is_suppressed():
    # het present + monoclonal but with NO co-located coverage (gCNV silent, no naivecov) no longer
    # makes a call: het must overlap coverage evidence to count, so a floating het -> no_call.
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 0, "call_type": "dup", "region_dcr": "1.3"}}
    het = {("S", "CRT"): {"present": True, "monoclonal": "True", "fws": "0.99", "median_vaf": "0.42",
                          "block_start": "400000", "block_end": "420000"}}
    row = next(r for r in integrate(gt, het, {}, {}, {}, genes, 0.025, 40))
    assert row["final_call"] == "no_call"
    assert row["concordance_class"] == "no_evidence"
    assert row["het_colocated"] == "False"
    assert row["n_supporting_lines"] == 0


def test_het_counts_only_when_colocated_with_gcnv_coverage():
    # het block overlapping the gCNV dup-segment span -> het counts -> cov+het amplification.
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "1.9",
                         "cov_start": "400000", "cov_end": "410000"}}
    het = {("S", "CRT"): {"present": True, "monoclonal": "True", "median_vaf": "0.42",
                          "block_start": "402000", "block_end": "406000"}}
    row = next(r for r in integrate(gt, het, {}, {}, {}, genes, 0.025, 40))
    assert row["het_colocated"] == "True"
    assert row["final_call"] == "amplification"
    assert row["concordance_class"] == "dup_repeat_embedded_junction"  # cov+het, no faceaway
    assert row["n_supporting_lines"] == 2


def test_het_far_from_coverage_is_dropped():
    # same coverage call, but the het block sits far from the dup segment (elsewhere in the wide
    # call window) -> het dropped -> coverage_only tentative, not a concordant dup.
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "1.9",
                         "cov_start": "403000", "cov_end": "406000"}}
    het = {("S", "CRT"): {"present": True, "monoclonal": "True", "median_vaf": "0.42",
                          "block_start": "440000", "block_end": "442000"}}  # ~34 kb away
    row = next(r for r in integrate(gt, het, {}, {}, {}, genes, 0.025, 40))
    assert row["het_colocated"] == "False"
    assert row["concordance_class"] == "coverage_only"
    assert row["final_call"] == "amplification_tentative"


def test_het_requires_monoclonal():
    # polyclonal -> het not interpretable -> falls back to no_evidence, NOT het_only_dup
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 0, "call_type": "dup", "region_dcr": "1.0"}}
    het = {("S", "CRT"): {"present": True, "monoclonal": "False", "fws": "0.5", "median_vaf": "0.42"}}
    row = next(r for r in integrate(gt, het, {}, {}, {}, genes, 0.025, 40))
    assert row["final_call"] == "no_call"
    assert row["concordance_class"] == "no_evidence"


def test_concat_amplicon_merges_headers(tmp_path):
    d = tmp_path / "amp"
    d.mkdir()
    (d / "a.amplicon_scores.tsv").write_text("sample\ttarget_gene\trank\nA\tCRT\t1\n")
    (d / "b.amplicon_scores.tsv").write_text("sample\ttarget_gene\trank\nB\tMDR1\t1\n")
    out = tmp_path / "amplicon_scores.tsv"
    n = concat_amplicon(str(d), out)
    lines = out.read_text().splitlines()
    assert n == 2
    assert lines[0] == "sample\ttarget_gene\trank"      # single header
    assert lines.count("sample\ttarget_gene\trank") == 1
    assert {lines[1].split("\t")[0], lines[2].split("\t")[0]} == {"A", "B"}
