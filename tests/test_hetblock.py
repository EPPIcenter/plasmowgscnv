"""hetblock unit tests: strand-bias verdict (against the §7 archetype) and block finding."""

from pf_cnv.hetblock import (
    HetResult,
    covers_gene,
    find_block,
    find_blocks,
    strand_bias_verdict,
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
    assert name == "S1|CRT|present|nsites20|covers_gene=TRUE"
    assert sub.read_text() == ""


def test_bed_name_covers_gene_false_and_na(tmp_path):
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    write_block_bed(_result(block_start=418720, block_end=441736, n_block_sites=36,
                            blocks=[(418720, 441736, 36)]), main, sub)
    assert main.read_text().strip().split("\t")[3].endswith("|covers_gene=FALSE")
    write_block_bed(_result(gene_start=None, gene_end=None), main, sub)
    assert main.read_text().strip().split("\t")[3].endswith("|covers_gene=NA")


def test_subthreshold_bed_also_carries_covers_gene(tmp_path):
    main, sub = tmp_path / "b.bed", tmp_path / "s.bed"
    write_block_bed(_result(present=False, reason="few_sites", n_block_sites=3), main, sub)
    assert main.read_text() == ""
    assert sub.read_text().strip().split("\t")[3] == \
        "S1|CRT|subthreshold:few_sites|nsites3|covers_gene=TRUE"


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
    # coordinate order, per-row nsites, and per-row covers_gene
    assert names[0] == "S1|CRT|present|nsites23|covers_gene=TRUE"
    assert names[1] == "S1|CRT|present|nsites36|covers_gene=FALSE"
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
    assert cols["blocks"] == "401883-414302:23;418720-441736:36"


def test_summary_blocks_column_empty_when_none(tmp_path):
    r = _result(present=False, reason="no_block", blocks=[])
    out = tmp_path / "x.het_summary.tsv"
    write_summary_tsv(r, out)
    # rstrip("\n") not strip(): `blocks` is the last column and empty, so a bare strip() would
    # swallow the trailing tab and drop the field entirely
    hdr, row = out.read_text().rstrip("\n").split("\n")
    cols = dict(zip(hdr.split("\t"), row.split("\t")))
    assert cols["n_blocks"] == "0" and cols["blocks"] == ""
