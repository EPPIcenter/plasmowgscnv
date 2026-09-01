"""naivecov: a sample with doubled depth in a gene window reads as ratio ~2 (dup)."""

import gzip

from pf_cnv.naivecov import (build_windows, profile, summarise,
                             write_blocks_bed, write_ratios_bed, _ratio_score)


def _write_regions(tmp_path, sid, rows):
    p = tmp_path / f"{sid}.regions.bed.gz"
    with gzip.open(p, "wt") as fo:
        for chrom, s, e, name, depth in rows:
            fo.write(f"{chrom}\t{s}\t{e}\t{name}\t{depth}\n")
    return str(p)


def test_ratio_detects_duplication(tmp_path):
    # 3 core windows (median depth reference) + 2 gene tiles per sample.
    # Sample A doubles depth over the gene tiles; B and C are flat.
    def rows(depth_gene, depth_core):
        r = [("Pf3D7_07_v3", 300000 + i * 10000, 310000 + i * 10000, "__core__", depth_core)
             for i in range(3)]
        # 4 consecutive gene tiles (enough for a >=3-window block)
        r += [("Pf3D7_07_v3", 402000 + i * 5000, 412000 + i * 5000, "CRT", depth_gene)
              for i in range(4)]
        return r

    files = [
        _write_regions(tmp_path, "A", rows(200, 100)),  # gene 2x the chrom median
        _write_regions(tmp_path, "B", rows(100, 100)),
        _write_regions(tmp_path, "C", rows(100, 100)),
    ]
    manifest = tmp_path / "m.tsv"
    manifest.write_text("sample\tcohort\nA\tc1\nB\tc1\nC\tc1\n")

    rowsout = profile(files, str(manifest))
    summ = {(r["sample"], r["gene"]): r for r in summarise(rowsout, 1.5, 0.5, min_block_windows=3)}
    # A: sample_norm=2.0, cluster median across {2,1,1}=1 -> ratio ~2 -> dup block
    assert summ[("A", "CRT")]["call"] == "dup"
    assert summ[("A", "CRT")]["block_median_ratio"] >= 1.5
    assert summ[("B", "CRT")]["call"] == "normal"


def test_small_in_region_block_beats_longer_out_of_region_block():
    # A small (3-window) DELETION inside the call window must be reported as the primary call even
    # though a LONGER (6-window) dup block sits elsewhere on the broad window. The old "longest block
    # anywhere" rule would have called the out-of-region dup and missed the real deletion.
    def row(start, ratio):
        return dict(sample="S", gene="hrp2", cohort="c1",
                    chrom="Pf3D7_08_v3", start=start, end=start + 1000, ratio=ratio)

    rows = []
    # in-region deletion: 3 windows @ ratio 0.2, inside call window (100000, 111000)
    for i in range(3):
        rows.append(row(101000 + i * 500, 0.2))
    # in-region flanks at ~1.0 so the del block is bounded
    rows += [row(100000, 1.0), row(105000, 1.0)]
    # out-of-region dup: 6 windows @ ratio 2.0, far away (a spurious sWGA block)
    for i in range(6):
        rows.append(row(300000 + i * 500, 2.0))
    rows += [row(295000, 1.0), row(305000, 1.0)]

    summ = {(r["sample"], r["gene"]): r
            for r in summarise(rows, 1.5, 0.5, min_block_windows=3,
                               call_bounds={"hrp2": (100000, 111000)})}
    r = summ[("S", "hrp2")]
    assert r["call"] == "del"                 # in-region deletion is the primary call
    assert r["in_call_region"] is True
    assert r["block_windows"] == 3
    assert r["novel_call"] == "dup"           # the longer out-of-region block is only an annotation
    assert r["novel_windows"] == 6


def test_covers_gene_call_type_aware():
    # covers_gene is call-type aware: a dup must ENCOMPASS the gene body; a del need only overlap it.
    gene_bounds = {"CRT": (100000, 102000)}
    call_bounds = {"CRT": (90000, 130000)}

    def block_rows(sample, first_start, ratio, n=15):
        return [dict(sample=sample, gene="CRT", cohort="c1", chrom="Pf3D7_07_v3",
                     start=first_start + i * 500, end=first_start + i * 500 + 1000, ratio=ratio)
                for i in range(n)]

    # DUP that spans the whole gene (98000..~107000) -> covers; DUP that only clips the gene end
    # (101500..~109000, overlaps but does not encompass) -> does NOT cover; DUP off-gene -> no.
    rows = (block_rows("DUP_SPAN", 98000, 2.0)
            + block_rows("DUP_CLIP", 101500, 2.0)
            + block_rows("DUP_OFF", 118000, 2.0)
            # DEL that only clips the gene end -> covers (a portion deleted is enough)
            + block_rows("DEL_CLIP", 101500, 0.1))
    summ = {r["sample"]: r for r in summarise(rows, 1.5, 0.5, min_block_windows=3,
                                              call_bounds=call_bounds, min_block_len=3000,
                                              gene_bounds=gene_bounds)}
    assert summ["DUP_SPAN"]["call"] == "dup" and summ["DUP_SPAN"]["covers_gene"] is True
    assert summ["DUP_CLIP"]["call"] == "dup" and summ["DUP_CLIP"]["in_call_region"] \
        and summ["DUP_CLIP"]["covers_gene"] is False      # overlaps but does not encompass
    assert summ["DUP_OFF"]["call"] == "dup" and summ["DUP_OFF"]["covers_gene"] is False
    assert summ["DEL_CLIP"]["call"] == "del" and summ["DEL_CLIP"]["covers_gene"] is True  # portion is enough


def test_block_max_gap_bridges_dips():
    # An elevated block with a brief interior dip below threshold: with no gap tolerance it splits
    # into two short blocks; with max_gap it stays one block spanning the full extent.
    def rows(ratios):
        return [dict(sample="S", gene="CRT", cohort="c1", chrom="Pf3D7_07_v3",
                     start=400000 + i * 500, end=400000 + i * 500 + 1000, ratio=r)
                for i, r in enumerate(ratios)]
    # 6 high, 2 dip, 6 high  (each window 500 bp step) -> dip spans ~1.5 kb
    ratios = [2.0] * 6 + [1.0, 1.0] + [2.0] * 6
    cb = {"CRT": (363968, 442800)}
    no_gap = summarise(rows(ratios), 1.5, 0.5, min_block_windows=3, call_bounds=cb,
                       min_block_len=0, max_gap=0)[0]
    bridged = summarise(rows(ratios), 1.5, 0.5, min_block_windows=3, call_bounds=cb,
                        min_block_len=0, max_gap=2000)[0]
    # no gap: longest unbroken run is 6 windows; bridged: 12 passing windows across the whole span
    assert no_gap["block_windows"] == 6
    assert bridged["block_windows"] == 12
    assert bridged["block_end"] - bridged["block_start"] > no_gap["block_end"] - no_gap["block_start"]


def test_min_block_len_gate():
    # A short but >=3-window dup that is under the bp floor must NOT be called; a longer one is.
    def rows(n, ratio):
        return [dict(sample="S", gene="CRT", cohort="c1", chrom="Pf3D7_07_v3",
                     start=400000 + i * 500, end=400000 + i * 500 + 1000, ratio=ratio)
                for i in range(n)]
    cb = {"CRT": (363968, 442800)}
    # 3 windows span ~2 kb -> below a 5 kb floor -> no call
    short = summarise(rows(3, 2.0), 1.5, 0.5, min_block_windows=3, call_bounds=cb, min_block_len=5000)
    assert short[0]["call"] == "normal"
    # 15 windows span ~8 kb -> above the floor -> dup
    long = summarise(rows(15, 2.0), 1.5, 0.5, min_block_windows=3, call_bounds=cb, min_block_len=5000)
    assert long[0]["call"] == "dup"


def test_write_bed_outputs(tmp_path):
    rows = [dict(sample="S", gene="hrp2", cohort="c1", chrom="Pf3D7_08_v3",
                 start=1370000 + i * 500, end=1370000 + i * 500 + 1000, ratio=0.1)
            for i in range(20)]
    summ = summarise(rows, 1.5, 0.5, min_block_windows=3,
                     call_bounds={"hrp2": (1369236, 1380299)}, min_block_len=5000,
                     gene_bounds={"hrp2": (1374236, 1375299)})
    blocks = tmp_path / "blocks.bed"
    ratios = tmp_path / "ratios.bed.gz"
    write_blocks_bed(summ, blocks)
    write_ratios_bed(rows, ratios)
    # block BED: BED6, del call, gene-coverage tier in the name, strand '+', 0-based tile coords
    line = blocks.read_text().strip().splitlines()[0].split("\t")
    assert len(line) == 6 and line[0] == "Pf3D7_08_v3" and line[5] == "+"
    # name = sample|gene|call|tier|nwin<N>; score = block_windows (uncapped)
    toks = line[3].split("|")
    assert toks[0:3] == ["S", "hrp2", "del"]
    assert toks[3] == "overlaps_gene=TRUE", "the block covers the hrp2 body"
    assert toks[4].startswith("len=") and toks[5].startswith("nwin=")
    assert toks[6] == "novel=FALSE" and toks[7] == "covers_gene=TRUE"
    assert int(line[4]) >= 3
    assert int(line[1]) == 1370000 and int(line[2]) == 1370000 + 19 * 500 + 1000
    # ratio BED (gzip): score = ratio*100, name carries the exact ratio
    with gzip.open(ratios, "rt") as fh:
        f = fh.readline().rstrip("\n").split("\t")
    assert f[3] == "S|hrp2|0.100" and f[4] == "10" and f[5] == "+"
    assert _ratio_score(2.0) == 200 and _ratio_score(0.5) == 50 and _ratio_score(50.0) == 1000


def test_build_windows_overlap(tmp_path):
    cr = tmp_path / "cr.tsv"
    cr.write_text("gene\tgene_id\tchrom\tgene_start\tgene_end\tstrand\tcall_start\tcall_end\tprov\n"
                  "CRT\tX\tPf3D7_07_v3\t403222\t406317\t+\t401883\t442800\tn\n")
    fai = tmp_path / "f.fai"
    fai.write_text("Pf3D7_07_v3\t1445207\t0\t60\t61\n")
    wins = build_windows(cr, fai, flank=250000, tile=10000, step=5000, core_bed_fn=None)
    gene = [w for w in wins if w[3] == "CRT"]
    assert len(gene) > 50          # overlapping tiles across the 500 kb window
    assert gene[1][1] - gene[0][1] == 5000  # step
