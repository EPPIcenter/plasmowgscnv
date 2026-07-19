"""Tidy reporting: calls/evidence/breakpoints split, copy_estimate, GCH1 array exception."""

from pf_cnv.integrate import (_copy_estimate, concat_amplicon, evidence_rows, integrate)


def test_copy_estimate_from_dcr():
    assert _copy_estimate("") == ""
    assert _copy_estimate("1.02") == "1"      # haploid normal
    assert _copy_estimate("1.9") == "2"       # dup
    assert _copy_estimate("0.05") == "0"      # deletion -> 0 copies
    assert _copy_estimate("2.7") == "3"
    assert _copy_estimate("junk") == ""


def test_gch1_amplification_relabelled_as_array():
    # GCH1 is a tandem array -> an amplification is reported as 'array_amplification'.
    genes = ["GCH1", "CRT"]
    gt = {("S", "GCH1"): {"gt": 1, "call_type": "dup", "region_dcr": "3.1"},
          ("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "1.9"}}
    rows = {r["gene"]: r for r in integrate(gt, {}, {}, {}, {}, genes, 0.025, 40)}
    assert rows["GCH1"]["final_call"] == "array_amplification"
    assert rows["GCH1"]["copy_estimate"] == "3"
    assert rows["CRT"]["final_call"] != "array_amplification"   # non-GCH1 keeps its dup label


def test_evidence_rows_long_format():
    # one integrated row explodes into one evidence line per line-of-evidence that has data.
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 1, "call_type": "dup", "region_dcr": "1.8",
                          "amplicon_ef": "0.97", "amplicon_top_structure": "CRT amplicon",
                          "call_source": "segment+amplicon", "coverage_qc": "pass"}}
    row = next(r for r in integrate(gt, {}, {}, {}, {}, genes, 0.025, 40))
    ev = {e["line"]: e for e in evidence_rows(row)}
    assert ev["coverage"]["call"] == 1 and ev["coverage"]["value"] == "1.8"
    assert ev["amplicon"]["call"] == 1 and "amplicon" in ev["amplicon"]["detail"].lower()
    # het/faceaway/naivecov had no data for this row -> no lines emitted
    assert "het" not in ev and "naivecov" not in ev


def test_evidence_amplicon_call_zero_when_not_source():
    # amplicon_ef present but the call did NOT come from amplicon -> the amplicon line reports call 0.
    genes = ["MDR1"]
    gt = {("S", "MDR1"): {"gt": 0, "call_type": "dup", "region_dcr": "1.0",
                          "amplicon_ef": "0.30", "call_source": "", "amplicon_top_structure": "x"}}
    row = next(r for r in integrate(gt, {}, {}, {}, {}, genes, 0.025, 40))
    amp = next(e for e in evidence_rows(row) if e["line"] == "amplicon")
    assert amp["call"] == 0 and amp["value"] == "0.30"


def test_het_only_dup_is_amplification():
    # cov=0, het present (monoclonal, blacklist-survived), no faceaway -> low-conf amplification
    # (not the old collapsed_paralog no_call). Models a hyperamplified CRT sample: coverage too
    # noisy to call, but the VAF-based divergence block is intact.
    genes = ["CRT"]
    gt = {("S", "CRT"): {"gt": 0, "call_type": "dup", "region_dcr": "1.3"}}
    het = {("S", "CRT"): {"present": True, "monoclonal": "True", "fws": "0.99", "median_vaf": "0.42"}}
    row = next(r for r in integrate(gt, het, {}, {}, {}, genes, 0.025, 40))
    assert row["final_call"] == "amplification"
    assert row["concordance_class"] == "het_only_dup"
    assert row["confidence"] == "low"
    assert row["n_supporting_lines"] == 1


def test_het_only_requires_monoclonal():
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
