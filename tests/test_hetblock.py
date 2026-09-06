"""hetblock unit tests: strand-bias verdict (against the §7 archetype) and block finding."""

from pf_cnv.hetblock import (
    HetResult,
    covers_gene,
    find_block,
    find_blocks,
    strand_bias_verdict,
    strand_odds_ratio,
    summarize,
    write_block_bed,
    write_summary_tsv,
)


def test_archetype_artifact_is_dropped():
    # Pf3D7_12_v3:975431 archetype: fwd alt 2/1465, rev alt 1021/2251 (strand-restricted)
    v = strand_bias_verdict(ref_fwd=1463, alt_fwd=2, ref_rev=1230, alt_rev=1021)
    assert v.drop
    assert v.vaf_fwd < 0.01 and v.vaf_rev > 0.4
    assert v.sb_phred > 60


def test_balanced_het_is_kept():
    # a real ~0.5 het: similar VAF on both strands
    v = strand_bias_verdict(ref_fwd=100, alt_fwd=95, ref_rev=110, alt_rev=100)
    assert not v.drop
    assert 0.4 < v.vaf_fwd < 0.6 and 0.4 < v.vaf_rev < 0.6


def test_shallow_minor_strand_not_flagged():
    # strand-restricted but the minor strand had almost no depth -> coverage issue, not SSE
    v = strand_bias_verdict(ref_fwd=2, alt_fwd=0, ref_rev=100, alt_rev=45, min_minor_depth=20)
    # minor strand (fwd) depth is only 2 (< 20), so the strand-restriction rule must not fire;
    # (extreme Fisher SB could still fire, so assert specifically on the ratio-rule reason)
    assert not any("strand-restricted" in r for r in v.reasons)


def test_find_block_longest_run():
    # two runs; the longer (by site count) wins
    positions = [100, 200, 300, 10000, 20000, 20500, 21000, 21500, 22000]
    block = find_block(positions, max_gap=4000)
    assert block == (20000, 22000, 5)


def test_find_block_respects_gap():
    positions = [100, 9000]  # gap 8900 > 4000 -> no run longer than 1
    assert find_block(positions, max_gap=4000)[2] == 1


# --------------------------------------------------------------------------- #
# covers_gene: does the block hit the GENE BODY, not just the wide call window?
# --------------------------------------------------------------------------- #
CRT_GENE = (403222, 406317)


def test_covers_gene_dup_requires_containment():
    # dup: the amplification must ENCOMPASS the gene body (naivecov's rule)
    assert covers_gene(401883, 412466, *CRT_GENE) == "TRUE"
    assert covers_gene(403222, 406317, *CRT_GENE) == "TRUE"        # exact bounds count
    # overlaps but does not contain -- the real CRT near-miss (5' short by 398 bp)
    assert covers_gene(403620, 412466, *CRT_GENE) == "FALSE"
    # entirely downstream of the gene (the distal Uganda block)
    assert covers_gene(418720, 441736, *CRT_GENE) == "FALSE"


def test_covers_gene_del_only_needs_overlap():
    assert covers_gene(405000, 409000, *CRT_GENE, call_type="del") == "TRUE"
    assert covers_gene(418720, 441736, *CRT_GENE, call_type="del") == "FALSE"


def test_covers_gene_unknown_is_na_not_false():
    assert covers_gene(None, None, *CRT_GENE) == "NA"
    assert covers_gene(401883, 412466, None, None) == "NA"


def _result(**kw):
    base = dict(sample="S1", chrom="Pf3D7_07_v3", region_start=363968, region_end=442800,
                n_candidate=50, n_het=20, n_artifact=1, n_blacklist=29,
                block_start=401883, block_end=412466, block_len=10584, n_block_sites=20,
                median_vaf=0.48, median_sb=3.0, fold_enrichment=20.0, present=True,
                gene="CRT", monoclonal="True", fws=0.99, reason="",
                gene_start=CRT_GENE[0], gene_end=CRT_GENE[1],
                blocks=[(401883, 412466, 20)])
    base.update(kw)
    return HetResult(**base)


def test_bed_name_carries_covers_gene(tmp_path):
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    write_block_bed(_result(), main, sub)
    name = main.read_text().strip().split("\t")[3]
    toks = name.split("|")
    assert toks[0:3] == ["S1", "CRT", "het_block"]
    assert toks[3] == "overlaps_gene=TRUE"
    assert toks[4].startswith("len=")
    assert toks[5] == "nsites=20"
    assert toks[6] == "subthreshold=none"
    assert toks[7] == "near_gene=TRUE"
    assert sub.read_text() == ""


def test_bed_name_covers_gene_false_and_na(tmp_path):
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    write_block_bed(_result(block_start=418720, block_end=441736, n_block_sites=36,
                            blocks=[(418720, 441736, 36)]), main, sub)
    assert "|overlaps_gene=FALSE|" in main.read_text().strip().split("\t")[3]
    write_block_bed(_result(gene_start=None, gene_end=None), main, sub)
    assert "|overlaps_gene=NA|" in main.read_text().strip().split("\t")[3]


def test_subthreshold_bed_also_carries_covers_gene(tmp_path):
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    # nothing qualified -> blocks empty -> the near-miss goes to the sub-threshold track
    write_block_bed(_result(present=False, reason="few_sites", n_block_sites=3, blocks=[]), main, sub)
    assert main.read_text() == ""
    toks = sub.read_text().strip().split("\t")[3].split("|")
    assert toks[0:3] == ["S1", "CRT", "het_block"]
    assert toks[5] == "nsites=3"
    assert toks[6] == "subthreshold=few_sites", "the near-miss REASON is the sub track's whole job"


# --------------------------------------------------------------------------- #
# multiple divergence blocks per sample
# --------------------------------------------------------------------------- #
def test_find_blocks_returns_every_run_in_order():
    positions = [100, 200, 300, 10000, 20000, 20500, 21000, 21500, 22000]
    assert find_blocks(positions, max_gap=4000) == [
        (100, 300, 3), (10000, 10000, 1), (20000, 22000, 5),
    ]
    # find_block still returns just the densest run
    assert find_block(positions, max_gap=4000) == (20000, 22000, 5)


def test_find_blocks_empty():
    assert find_blocks([], max_gap=4000) == []


def test_bed_writes_one_row_per_qualifying_block(tmp_path):
    # the real Uganda architecture: gene-proximal block + a denser distal one
    prox, dist = (401883, 414302, 23), (418720, 441736, 36)
    r = _result(block_start=dist[0], block_end=dist[1], n_block_sites=dist[2],
                blocks=[prox, dist])
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    write_block_bed(r, main, sub)
    lines = main.read_text().strip().split("\n")
    assert len(lines) == 2
    names = [ln.split("\t")[3] for ln in lines]
    # coordinate order, per-row nsites, and the distal block reports BOTH gene predicates as
    # FALSE: it cleared every threshold but never reaches the CRT body, so it stays visible in the
    # track without counting as evidence about CRT (the old `off_gene` token said this).
    assert names[0].startswith("S1|CRT|het_block|overlaps_gene=TRUE|") and "nsites=23" in names[0]
    t1 = names[1].split("|")
    assert t1[0:4] == ["S1", "CRT", "het_block", "overlaps_gene=FALSE"]
    assert t1[5] == "nsites=36" and t1[7] == "near_gene=FALSE"
    # BED coords are 0-based half-open off the 1-based block bounds
    assert lines[0].split("\t")[1:3] == ["401882", "414302"]
    assert sub.read_text() == ""


def test_subthreshold_stays_single_row(tmp_path):
    r = _result(present=False, reason="few_sites", n_block_sites=3, blocks=[])
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    write_block_bed(r, main, sub)
    assert main.read_text() == ""
    assert len(sub.read_text().strip().split("\n")) == 1


def test_summary_blocks_column_round_trips(tmp_path):
    r = _result(blocks=[(401883, 414302, 23), (418720, 441736, 36)])
    out = tmp_path / "x.het_summary.tsv"
    write_summary_tsv(r, out)
    hdr, row = out.read_text().strip().split("\n")
    cols = dict(zip(hdr.split("\t"), row.split("\t")))
    assert cols["n_blocks"] == "2"
    # blocks are held 1-based inclusive internally and REPORTED 0-based half-open, so only the
    # starts move -- 401883 -> 401882. Subtracting from the ends too would shorten every block.
    assert cols["blocks"] == "401882-414302:23;418719-441736:36"


def test_summary_blocks_column_empty_when_none(tmp_path):
    r = _result(present=False, reason="no_block", blocks=[])
    out = tmp_path / "x.het_summary.tsv"
    write_summary_tsv(r, out)
    # rstrip("\n") not strip(): `blocks` is the last column and empty, so a bare strip() would
    # swallow the trailing tab and drop the field entirely
    hdr, row = out.read_text().rstrip("\n").split("\n")
    cols = dict(zip(hdr.split("\t"), row.split("\t")))
    assert cols["n_blocks"] == "0" and cols["blocks"] == ""


# --------------------------------------------------------------------------- #
# `present` is about THE GENE, not the (mostly non-gene) call window
# --------------------------------------------------------------------------- #
def _sites(*spans):
    """het records at 200 bp spacing across each (start, end)."""
    out = []
    for a, b in spans:
        out += [(p, 0.5, 3.0) for p in range(a, b + 1, 200)]
    return out


def test_present_requires_a_block_at_the_gene():
    # one qualifying block, 10 kb wide, sitting well away from the CRT body
    r = summarize(_sites((430000, 440000)), n_candidate=60, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                  gene_start=403222, gene_end=406317)
    assert len(r.blocks) == 1          # still found and still reported
    assert r.present is False          # but it says nothing about CRT
    assert r.reason == "off_gene"


def test_present_true_when_a_block_reaches_the_gene():
    r = summarize(_sites((401000, 412000)), n_candidate=60, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                  gene_start=403222, gene_end=406317)
    assert r.present is True and r.reason == ""


def test_off_gene_block_alongside_a_gene_block_still_present():
    r = summarize(_sites((401000, 412000), (430000, 440000)),
                  n_candidate=120, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                  gene_start=403222, gene_end=406317)
    assert len(r.blocks) == 2 and r.present is True


def test_flank_lets_a_near_miss_count():
    # ends 1 kb short of the gene: inside the default 2 kb flank
    r = summarize(_sites((396000, 402000)), n_candidate=40, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                  gene_start=403222, gene_end=406317)
    assert r.present is True
    r0 = summarize(_sites((396000, 402000)), n_candidate=40, n_artifact=0, n_blacklist=0,
                   sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                   gene_start=403222, gene_end=406317, present_gene_flank=0)
    assert r0.present is False


def test_no_gene_bounds_falls_back_to_window_wide_presence():
    r = summarize(_sites((430000, 440000)), n_candidate=60, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800)
    assert r.present is True and r.reason == ""


# --------------------------------------------------------------------------- #
# anchored block bridging
# --------------------------------------------------------------------------- #
def test_bridging_joins_two_blocks_across_a_wide_gap():
    # two dense blocks 16 kb apart -- the chr11 13-11++ shape (7.7-14.5 kb internal gaps)
    left = [1000, 1500, 2000, 2500, 3000]
    right = [19000, 19500, 20000, 20500, 21000]
    assert find_blocks(left + right, max_gap=4000) == [(1000, 3000, 5), (19000, 21000, 5)]
    assert find_blocks(left + right, max_gap=4000,
                       bridge_gap=20000, bridge_min_sites=5) == [(1000, 21000, 10)]


def test_bridging_never_chains_isolated_sites():
    # THE reason bridging exists rather than a larger max_gap: scattered singletons must stay apart
    scattered = [1000, 20000, 40000, 60000, 80000]
    assert find_blocks(scattered, max_gap=4000,
                       bridge_gap=25000, bridge_min_sites=5) == [
        (1000, 1000, 1), (20000, 20000, 1), (40000, 40000, 1),
        (60000, 60000, 1), (80000, 80000, 1)]


def test_bridging_absorbs_a_stray_between_two_anchors_but_it_cannot_end_a_bridge():
    left = [1000, 1500, 2000, 2500, 3000]
    stray = [11000]
    right = [19000, 19500, 20000, 20500, 21000]
    # the stray is swallowed and COUNTED (11 sites), and the bridge is measured anchor-to-anchor
    assert find_blocks(left + stray + right, max_gap=4000,
                       bridge_gap=20000, bridge_min_sites=5) == [(1000, 21000, 11)]
    # ...but a stray alone cannot pull an anchor across: drop the right block and nothing merges
    assert find_blocks(left + stray, max_gap=4000,
                       bridge_gap=20000, bridge_min_sites=5) == [(1000, 3000, 5), (11000, 11000, 1)]


def test_bridge_respects_min_sites_and_min_len():
    left = [1000, 1500, 2000, 2500, 3000]
    small = [19000, 19100, 19200]                 # 3 sites, 201 bp
    # too few sites to anchor
    assert len(find_blocks(left + small, max_gap=4000,
                           bridge_gap=20000, bridge_min_sites=5)) == 2
    # enough sites, but too short to anchor
    assert len(find_blocks(left + small, max_gap=4000, bridge_gap=20000,
                           bridge_min_sites=3, bridge_min_len=1000)) == 2
    # both satisfied -> bridged
    assert find_blocks(left + small, max_gap=4000, bridge_gap=20000,
                       bridge_min_sites=3, bridge_min_len=200) == [(1000, 19200, 8)]


def test_bridge_gap_at_or_below_max_gap_is_a_noop():
    positions = [1000, 1500, 2000, 2500, 3000, 19000, 19500, 20000, 20500, 21000]
    plain = find_blocks(positions, max_gap=4000)
    assert find_blocks(positions, max_gap=4000, bridge_gap=0) == plain
    assert find_blocks(positions, max_gap=4000, bridge_gap=4000) == plain


def test_find_block_still_returns_the_densest_run_and_honours_bridging():
    positions = [1000, 1500, 20000, 20500, 21000, 21500, 22000]
    assert find_block(positions, max_gap=4000) == (20000, 22000, 5)
    assert find_block(positions, max_gap=4000,
                      bridge_gap=20000, bridge_min_sites=2) == (1000, 22000, 7)


def test_max_block_gap_reports_what_bridging_would_have_to_span():
    # the measurement column: two qualifying blocks 18 kb apart (430000 -> 412000 = 18000)
    r = summarize(_sites((401000, 412000), (430000, 440000)),
                  n_candidate=120, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                  gene_start=403222, gene_end=406317)
    assert len(r.blocks) == 2 and r.max_block_gap == 18000
    # bridging with that much reach collapses them into one, and there is then no gap left to report
    r2 = summarize(_sites((401000, 412000), (430000, 440000)),
                   n_candidate=120, n_artifact=0, n_blacklist=0,
                   sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                   gene_start=403222, gene_end=406317,
                   bridge_gap=20000, bridge_min_sites=5)
    assert len(r2.blocks) == 1 and r2.max_block_gap is None
    assert r2.blocks[0][0] == 401000 and r2.blocks[0][1] == 440000


def test_max_block_gap_is_none_with_a_single_block():
    r = summarize(_sites((401000, 412000)), n_candidate=60, n_artifact=0, n_blacklist=0,
                  sample="S", chrom="Pf3D7_07_v3", start=363968, end=442800,
                  gene_start=403222, gene_end=406317)
    assert r.max_block_gap is None


# --- SOR: strand bias as an effect size, not a p-value -----------------------------------


def test_sor_flags_the_archetype_artifact():
    """The doc's §4 archetype (alt almost entirely on one strand) is well over GATK's cutoff."""
    assert strand_odds_ratio(ref_fwd=1463, alt_fwd=2, ref_rev=1230, alt_rev=1021) > 3


def test_sor_keeps_a_balanced_het():
    assert strand_odds_ratio(ref_fwd=100, alt_fwd=95, ref_rev=110, alt_rev=100) < 3


def test_sor_is_scale_invariant():
    """The whole point of an effect size: 10x the depth, same answer.

    The Fisher Phred on these same two tables goes from ~9 to ~88 -- which is why the Phred arm
    was a depth-varying filter and SOR replaces it.
    """
    small = strand_odds_ratio(ref_fwd=100, alt_fwd=95, ref_rev=110, alt_rev=100)
    big = strand_odds_ratio(ref_fwd=1000, alt_fwd=950, ref_rev=1100, alt_rev=1000)
    assert abs(small - big) < 0.05


def test_sor_arm_drops_and_phred_arm_is_off_by_default():
    v = strand_bias_verdict(ref_fwd=1463, alt_fwd=2, ref_rev=1230, alt_rev=1021)
    assert v.drop
    assert any(r.startswith("SOR=") for r in v.reasons)
    assert not any(r.startswith("fisherSB=") for r in v.reasons)


def test_phred_arm_can_be_re_enabled():
    v = strand_bias_verdict(ref_fwd=1463, alt_fwd=2, ref_rev=1230, alt_rev=1021,
                            sor_hard=None, sb_hard=60.0)
    assert v.drop and any(r.startswith("fisherSB=") for r in v.reasons)


def test_a_mild_skew_no_longer_depends_on_depth():
    """Per-strand VAF 0.40/0.25 -- above the ratio rule, so only the bias arm can drop it."""
    def counts(depth):
        h = depth // 2
        return dict(ref_fwd=round(h * 0.60), alt_fwd=round(h * 0.40),
                    ref_rev=round(h * 0.75), alt_rev=round(h * 0.25))
    shallow = strand_bias_verdict(**counts(200))
    deep = strand_bias_verdict(**counts(5000))
    assert not shallow.drop and not deep.drop          # SOR: same verdict at both depths
    assert strand_bias_verdict(**counts(200), sor_hard=None, sb_hard=60.0).drop is False
    assert strand_bias_verdict(**counts(5000), sor_hard=None, sb_hard=60.0).drop is True
