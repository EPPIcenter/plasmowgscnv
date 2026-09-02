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
    assert got == [("c1", 1000, 3000, "covscan_blocks,gcnv_blocks")]


def test_read_blocks_pads_and_never_goes_negative(tmp_path):
    f = tmp_path / "b.bed"
    f.write_text("c1\t10\t20\tSAMP|G|dup\n")
    assert read_blocks([str(f)], "SAMP", pad=5000) == [("c1", 0, 5020, "b")]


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
