"""naivecov: a sample with doubled depth in a gene window reads as ratio ~2 (dup)."""

import gzip

from pf_cnv.naivecov import build_windows, profile, summarise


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
