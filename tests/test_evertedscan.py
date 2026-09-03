"""evertedscan: reciprocity clustering, rejection reasons, block reading, sWGA gating."""

from dataclasses import dataclass

import pytest

from pf_cnv.evertedscan import (
    Pair,
    _clean_everted,
    call_junctions,
    cluster,
    coverage_class_for,
    read_blocks,
    write_tsv,
)


# --- the orientation/quality predicate ------------------------------------------------------
@dataclass
class FakeRead:
    pos: int = 1000
    mpos: int = 20000
    mapping_quality: int = 60
    reference_id: int = 1
    next_reference_id: int = 1
    is_reverse: bool = True
    mate_is_reverse: bool = False
    is_paired: bool = True
    is_unmapped: bool = False
    mate_is_unmapped: bool = False
    is_secondary: bool = False
    is_supplementary: bool = False
    is_duplicate: bool = False
    is_qcfail: bool = False


def test_accepts_a_textbook_everted_pair():
    assert _clean_everted(FakeRead(), 20)


@pytest.mark.parametrize("field", ["is_unmapped", "is_secondary", "is_supplementary",
                                   "is_duplicate", "is_qcfail", "mate_is_unmapped"])
def test_rejects_every_flag_the_shipped_counter_ignores(field):
    assert not _clean_everted(FakeRead(**{field: True}), 20)


def test_rejects_a_mate_on_another_contig():
    """The bug in the shipped faceaway counter: it checks mpos but never the mate's contig."""
    assert not _clean_everted(FakeRead(next_reference_id=7), 20)


def test_rejects_wrong_orientation_and_low_mapq():
    assert not _clean_everted(FakeRead(is_reverse=False), 20)      # not everted
    assert not _clean_everted(FakeRead(mate_is_reverse=True), 20)  # both reverse = DTD, not tandem
    assert not _clean_everted(FakeRead(pos=30000), 20)             # pos > mpos
    assert not _clean_everted(FakeRead(mapping_quality=19), 20)


# --- clustering must be RECIPROCAL ----------------------------------------------------------
def test_a_tight_reciprocal_cluster_stays_one_cluster():
    pairs = [Pair(1000 + i * 20, 20000 + i * 20, 60) for i in range(10)]
    assert len(cluster(pairs, tol=500)) == 1


def test_left_aligned_but_right_smeared_pairs_do_not_merge():
    """A chimera piles up on one anchor and scatters on the other; that must not read as one
    junction. Clustering on the left anchor alone would wrongly merge these."""
    pairs = [Pair(1000, 20000, 60), Pair(1010, 40000, 60), Pair(1020, 60000, 60)]
    assert len(cluster(pairs, tol=500)) == 3


# --- rejection reasons ----------------------------------------------------------------------
def _call(pairs, **kw):
    kw.setdefault("blacklist", {})
    kw.setdefault("min_pairs", 5)
    kw.setdefault("min_span", 1000)
    kw.setdefault("anchor_tol", 500)
    kw.setdefault("max_spread", 2000)
    return call_junctions(pairs, sample="S", chrom="c1", block=(0, 100000),
                          block_source="test", **kw)


def test_a_real_junction_is_a_candidate():
    js = _call([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(8)])
    assert len(js) == 1 and js[0].status == "candidate"
    assert js[0].n_pairs == 8 and js[0].span == pytest.approx(19000, abs=100)


def test_too_few_pairs_is_rejected():
    js = _call([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(3)])
    assert js[0].status == "rejected" and any("n_pairs" in r for r in js[0].reasons)


def test_short_range_background_is_rejected():
    """The dominant everted background is short-range -- 18,264 of 28,670 pairs in the audit
    cohort had an apparent insert under 1 kb."""
    js = _call([Pair(1000 + i * 10, 1400 + i * 10, 60) for i in range(8)])
    assert js[0].status == "rejected" and any("span<" in r for r in js[0].reasons)


def test_a_blacklisted_anchor_is_rejected():
    bl = {"c1": ([900], [1200])}          # 1-based inclusive, as load_blacklist produces
    js = _call([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(8)], blacklist=bl)
    assert js[0].status == "rejected" and "blacklisted_anchor" in js[0].reasons


# --- block reading --------------------------------------------------------------------------
def test_read_blocks_filters_by_sample_and_merges_across_tracks(tmp_path):
    a = tmp_path / "gcnv_blocks.bed"
    a.write_text("c1\t1000\t2000\tSAMP|GENE|dup|len=1000\n"
                 "c1\t9000\t9500\tOTHER|GENE|dup|len=500\n")
    b = tmp_path / "covscan_blocks.bed"
    b.write_text("c1\t1800\t3000\tSAMP|GENE|dup|len=1200\n")
    got = read_blocks([str(a), str(b)], "SAMP", pad=0)
    assert got == [("c1", 1000, 3000, "covscan_blocks,gcnv_blocks", "dup")]


def test_read_blocks_pads_and_never_goes_negative(tmp_path):
    f = tmp_path / "b.bed"
    f.write_text("c1\t10\t20\tSAMP|G|dup\n")
    assert read_blocks([str(f)], "SAMP", pad=5000) == [("c1", 0, 5020, "b", "dup")]


# --- the sWGA gate --------------------------------------------------------------------------
def _one_candidate():
    return _call([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(8)])


def test_uniform_sample_calls_the_junction(tmp_path):
    out = tmp_path / "o.tsv"
    assert write_tsv(_one_candidate(), out, "uniform") == 1
    assert "\t1\tcandidate\t" in out.read_text()


def test_swga_like_sample_reports_but_does_not_call(tmp_path):
    """Project directive: sWGA everted background is 2.4x higher, so discovery there is
    reported and not called -- the standalone treatment Delly gets."""
    out = tmp_path / "o.tsv"
    assert write_tsv(_one_candidate(), out, "swga_like") == 0
    body = out.read_text()
    assert "swga_suppressed" in body and "coverage_class=swga_like" in body


def test_unknown_coverage_class_stays_callable(tmp_path):
    """covscan not having run must not silently suppress every candidate."""
    out = tmp_path / "o.tsv"
    assert write_tsv(_one_candidate(), out, "unknown") == 1


def test_coverage_class_lookup(tmp_path):
    f = tmp_path / "covscan_samples.tsv"
    f.write_text("sample\tcoverage_class\nA\tuniform\nB\tswga_like\n")
    assert coverage_class_for(str(f), "A") == "uniform"
    assert coverage_class_for(str(f), "B") == "swga_like"
    assert coverage_class_for(str(f), "MISSING") == "unknown"
    assert coverage_class_for(None, "A") == "unknown"
    assert coverage_class_for(str(tmp_path / "nope.tsv"), "A") == "unknown"


# --- known-boundary annotation: the point of a discovery table is which boundaries are NEW -----
from pf_cnv.evertedscan import Junction, load_known_boundaries, match_known  # noqa: E402


def _j(chrom="c1", ls=1000, le=1200, rs=20000, re_=20200):
    return Junction(sample="S", chrom=chrom, block_start=0, block_end=99999, block_source="t",
                    left_start=ls, left_end=le, right_start=rs, right_end=re_,
                    n_pairs=30, span=re_ - ls, left_spread=le - ls, right_spread=re_ - rs,
                    median_mapq=60.0)


KNOWN = [("c1", 900, 1100, 19900, 20100, "BP_1")]


def test_a_rediscovered_boundary_is_flagged_known():
    assert match_known(_j(), KNOWN, tol=3000) == "BP_1"


def test_a_boundary_beyond_the_tolerance_is_novel():
    assert match_known(_j(ls=50000, le=50200, rs=90000, re_=90200), KNOWN, tol=3000) == ""


def test_matching_only_ONE_boundary_is_not_a_match():
    """Several MDR1 catalogue rows share a left breakpoint and differ by 20 kb on the right, so a
    one-sided match is a DIFFERENT event, not a rediscovery."""
    assert match_known(_j(rs=90000, re_=90200), KNOWN, tol=3000) == ""


def test_known_match_is_contig_aware():
    assert match_known(_j(chrom="c2"), KNOWN, tol=3000) == ""


def test_load_known_boundaries_includes_use0_rows(tmp_path):
    """`use=0` switches a row off for CALLING; it is still a known boundary."""
    f = tmp_path / "t.tsv"
    cols = ["chrom", "first_breakpoint_start", "first_breakpoint_end", "second_breakpoint_start",
            "second_breakpoint_end", "start_gene_id", "end_gene_id", "breakpoint_name",
            "breakpoint_id", "target_gene", "use", "note"]
    f.write_text("\t".join(cols) + "\n"
                 + "c1\t900\t1100\t19900\t20100\tg1\tg2\tn\tBP_ON\tG\t1\t\n"
                 + "c1\t500\t600\t8000\t8100\tg1\tg2\tn\tBP_OFF\tG\t0\t\n")
    got = load_known_boundaries(str(f))
    assert {b[-1] for b in got} == {"BP_ON", "BP_OFF"}
    assert load_known_boundaries(None) == []


def test_rejected_clusters_are_not_published_by_default(tmp_path):
    """A discovery table should carry junctions, not every structural near-miss."""
    from pf_cnv.evertedscan import Pair, call_junctions, write_tsv
    js = call_junctions([Pair(1000 + i * 10, 1400 + i * 10, 60) for i in range(8)],  # span too short
                        sample="S", chrom="c1", block=(0, 9999), block_source="t",
                        blacklist={}, min_pairs=5, min_span=1000, anchor_tol=500, max_spread=2000)
    assert js and js[0].status == "rejected"
    out = tmp_path / "o.tsv"
    write_tsv(js, out, "uniform")
    assert len(out.read_text().strip().split("\n")) == 1          # header only
    write_tsv(js, out, "uniform", emit_rejected=True)
    assert len(out.read_text().strip().split("\n")) == 2          # header + the rejected row


def test_evidence_columns_are_populated(tmp_path):
    from pf_cnv.evertedscan import Pair, call_junctions, write_tsv
    pairs = [Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(30)]
    pairs += [Pair(50000, 51500, 60)]                    # unrelated short-range background
    js = call_junctions(pairs, sample="S", chrom="c1", block=(0, 99999), block_source="t",
                        blacklist={}, min_pairs=5, min_span=1000, anchor_tol=500, max_spread=2000)
    main = [j for j in js if j.n_pairs == 30][0]
    assert main.block_everted_total == 31
    assert main.frac_block_everted == pytest.approx(30 / 31, abs=1e-4)
    out = tmp_path / "o.tsv"
    write_tsv(js, out, "uniform")
    hdr = out.read_text().split("\n")[0].split("\t")
    for c in ("block_everted_total", "frac_block_everted", "known_breakpoint", "novelty"):
        assert c in hdr


# --- collapsed-paralog rejection: the only thing that separates artifact from junction --------
from pf_cnv.evertedscan import (  # noqa: E402
    _family_key,
    load_paralog_families,
    same_paralog_family,
)

FAMS = {"c1": [(900, 1100, "erythrocyte membrane protein 1 pfemp1"),
               (19900, 20100, "erythrocyte membrane protein 1 pfemp1"),
               (50000, 50200, "rifin")]}


def test_family_key_collapses_pseudogenes_into_their_family():
    """`rifin` and `rifin, pseudogene` are one family; deriving the key from the description
    keeps this in sync with build_het_blacklist.py without duplicating its pattern list."""
    assert _family_key("rifin, pseudogene") == _family_key("rifin") == "rifin"
    assert _family_key("erythrocyte membrane protein 1, PfEMP1") == \
        "erythrocyte membrane protein 1 pfemp1"


def test_both_anchors_in_one_family_is_rejected():
    """PfEMP1 <-> PfEMP1 is reads mismapping between two var genes, not a tandem duplication.
    All 10 novel calls in the 94-sample cohort were exactly this."""
    j = _j()
    assert same_paralog_family(j, FAMS, win=3000) == "erythrocyte membrane protein 1 pfemp1"


def test_anchors_in_DIFFERENT_families_are_kept():
    j = _j(rs=50000, re_=50100)          # right anchor is rifin, left is PfEMP1
    assert same_paralog_family(j, FAMS, win=3000) == ""


def test_a_junction_away_from_any_family_is_kept():
    j = _j(ls=300000, le=300200, rs=400000, re_=400200)
    assert same_paralog_family(j, FAMS, win=3000) == ""


def test_the_window_is_respected():
    j = _j(ls=1000, le=1200, rs=30000, re_=30200)   # right anchor 9.9 kb from the second var
    assert same_paralog_family(j, FAMS, win=3000) == ""
    assert same_paralog_family(j, FAMS, win=11000) != ""


def test_no_paralog_file_disables_the_rule():
    assert same_paralog_family(_j(), {}, win=3000) == ""
    assert load_paralog_families(None) == {}


def test_call_junctions_records_the_paralog_reason():
    from pf_cnv.evertedscan import Pair, call_junctions
    js = call_junctions([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(30)],
                        sample="S", chrom="c1", block=(0, 99999), block_source="t",
                        blacklist={}, min_pairs=5, min_span=1000, anchor_tol=500,
                        max_spread=2000, families=FAMS, family_win=3000)
    assert js[0].status == "rejected"
    assert any(r.startswith("same_paralog_family=") for r in js[0].reasons)


def test_paralog_bed_is_parsed_with_family_keys(tmp_path):
    f = tmp_path / "paralog_genes.bed"
    f.write_text("# header\n"
                 "c1\t900\t1100\tPF3D7_0712000|erythrocyte membrane protein 1, PfEMP1\n"
                 "c1\t50000\t50200\tPF3D7_0711900|rifin, pseudogene\n")
    got = load_paralog_families(str(f))
    assert got["c1"][0][2] == "erythrocyte membrane protein 1 pfemp1"
    assert got["c1"][1][2] == "rifin"


# --- anchor_context is an ANNOTATION, never a filter -----------------------------------------
from pf_cnv.evertedscan import anchor_context, load_genes  # noqa: E402

GENES = {"c1": [(900, 1100, "G_A", "kinase"), (19900, 20100, "G_B", "phosphatase"),
                (500, 30000, "G_BIG", "big gene"),
                (40000, 40200, "G_C", "rifin"), (60000, 60200, "G_D", "rifin")]}


def test_same_gene_is_annotated_not_rejected():
    """A dup SHORTER than a gene is same-gene by construction -- 5 curated
    PfGCH1_promoter_dup_1 matches in the 2,204-sample cohort are exactly this, so this must
    label rather than reject."""
    j = _j(ls=1000, le=1100, rs=20000, re_=20100)   # both inside G_BIG
    assert anchor_context(j, GENES, {}, win=0) == "same_gene"


def test_cross_gene_when_the_two_anchors_are_different_genes():
    g = {"c1": [(900, 1100, "G_A", "kinase"), (19900, 20100, "G_B", "phosphatase")]}
    assert anchor_context(_j(), g, {}, win=100) == "cross_gene"


def test_same_family_wins_over_cross_gene():
    g = {"c1": [(900, 1100, "G_C", "rifin"), (19900, 20100, "G_D", "rifin")]}
    assert anchor_context(_j(), g, {}, win=100) == "same_paralog_family"


def test_intergenic_when_no_gene_is_near_either_anchor():
    g = {"c1": [(500000, 500100, "G_X", "kinase")]}
    assert anchor_context(_j(), g, {}, win=100) == "intergenic"


def test_unknown_without_a_gff():
    assert anchor_context(_j(), {}, {}, win=100) == "unknown"


def test_anchor_context_never_changes_the_status():
    """The whole point: annotating same_gene must leave the junction callable."""
    from pf_cnv.evertedscan import Pair, call_junctions
    js = call_junctions([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(30)],
                        sample="S", chrom="c1", block=(0, 99999), block_source="t",
                        blacklist={}, min_pairs=5, min_span=1000, anchor_tol=500,
                        max_spread=2000, genes=GENES, anchor_win=0)
    assert js[0].anchor_context == "same_gene"
    assert js[0].status == "candidate"          # annotated, NOT rejected


def test_n_novel_in_sample_is_reported(tmp_path):
    from pf_cnv.evertedscan import Pair, call_junctions, write_tsv
    js = call_junctions([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(30)]
                        + [Pair(80000 + i * 10, 95000 + i * 10, 60) for i in range(30)],
                        sample="S", chrom="c1", block=(0, 999999), block_source="t",
                        blacklist={}, min_pairs=5, min_span=1000, anchor_tol=500, max_spread=2000)
    out = tmp_path / "o.tsv"
    write_tsv(js, out, "uniform")
    body = [ln.split("\t") for ln in out.read_text().strip().split("\n")]
    i = body[0].index("n_novel_in_sample")
    assert {r[i] for r in body[1:]} == {"2"}


def test_load_genes_reads_veupathdb_feature_types(tmp_path):
    """VEuPathDB writes protein_coding_gene, not `gene` -- matching only `gene` annotates nothing."""
    f = tmp_path / "t.gff"
    f.write_text("##gff-version 3\n"
                 "c1\tdb\tprotein_coding_gene\t100\t200\t.\t+\t.\tID=G1;description=rifin\n"
                 "c1\tdb\tmRNA\t100\t200\t.\t+\t.\tID=G1.1\n"
                 "c1\tdb\tncRNA_gene\t300\t400\t.\t+\t.\tID=G2;description=RUF6\n")
    g = load_genes(str(f))
    assert [x[2] for x in g["c1"]] == ["G1", "G2"]
    assert g["c1"][0][3] == "rifin"
    assert load_genes(None) == {}


# --- covscan QC is carried as annotation: coverage_class alone misses hybrid capture ----------
from pf_cnv.evertedscan import sample_qc_for  # noqa: E402


def test_sample_qc_carries_class_qc_and_dispersion(tmp_path):
    f = tmp_path / "covscan_samples.tsv"
    f.write_text("sample\tcoverage_class\tcovscan_qc\tdispersion\n"
                 "OHP1525\tuniform\tnoisy\t0.7843\n"
                 "GOOD\tuniform\tpass\t0.1554\n")
    ohp = sample_qc_for(str(f), "OHP1525")
    assert ohp == {"coverage_class": "uniform", "covscan_qc": "noisy", "dispersion": "0.7843"}
    assert sample_qc_for(str(f), "GOOD")["covscan_qc"] == "pass"
    assert sample_qc_for(str(f), "MISSING")["coverage_class"] == "unknown"
    assert sample_qc_for(None, "GOOD")["coverage_class"] == "unknown"


def test_hybrid_capture_still_CALLS_but_is_flagged(tmp_path):
    """A capture library reads as `uniform`, so the sWGA gate does not suppress it -- by design,
    since suppressing on QC would also drop ordinary noisy-but-real samples. The QC columns are
    what make it triageable: OHP* ran 24.2 novel junctions/sample vs 0.027 for ordinary samples."""
    f = tmp_path / "covscan_samples.tsv"
    f.write_text("sample\tcoverage_class\tcovscan_qc\tdispersion\nOHP1525\tuniform\tnoisy\t0.7843\n")
    qc = sample_qc_for(str(f), "OHP1525")
    out = tmp_path / "o.tsv"
    assert write_tsv(_one_candidate(), out, qc["coverage_class"], qc=qc) == 1   # still called
    body = out.read_text().strip().split("\n")
    hdr, row = body[0].split("\t"), body[1].split("\t")
    assert row[hdr.index("covscan_qc")] == "noisy"
    assert row[hdr.index("dispersion")] == "0.7843"


# --- coverage_direction: a tandem dup MUST elevate coverage -----------------------------------
def test_coverage_direction_is_carried_from_the_block(tmp_path):
    """The DBLMSP<->DBLMSP2 lesson: 21/21 carriers had a covscan de-novo DELETION and no dup
    anywhere in 2,204 samples, yet every junction was MAPQ 60 with tight reciprocal anchors.
    Everted pairs sitting in a `del` block are mismapping, whatever the MAPQ says."""
    from pf_cnv.evertedscan import Pair, call_junctions, write_tsv
    js = call_junctions([Pair(1000 + i * 10, 20000 + i * 10, 60) for i in range(30)],
                        sample="S", chrom="c1", block=(0, 99999), block_source="covscan_discovery",
                        block_kind="del", blacklist={}, min_pairs=5, min_span=1000,
                        anchor_tol=500, max_spread=2000)
    assert js[0].coverage_direction == "del"
    out = tmp_path / "o.tsv"
    write_tsv(js, out, "uniform")
    hdr, row = [ln.split("\t") for ln in out.read_text().strip().split("\n")]
    assert row[hdr.index("coverage_direction")] == "del"
    # reported, not rejected -- the caller decides
    assert row[hdr.index("status")] == "candidate"


def test_read_blocks_merges_directions_across_tracks(tmp_path):
    f = tmp_path / "covscan_discovery_blocks.bed"
    f.write_text("c1\t1000\t2000\tS|outside_target|del|len=1000\n"
                 "c1\t1900\t3000\tS|outside_target|dup|len=1100\n")
    got = read_blocks([str(f)], "S", pad=0)
    assert got == [("c1", 1000, 3000, "covscan_discovery_blocks", "del,dup")]
