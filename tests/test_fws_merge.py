"""fws_merge: the split-BAM outer-join must reproduce the un-split full-cohort AD table exactly.

Strategy: model per-sample, per-site allele read counts (the one thing that does NOT depend on
cohort composition), then generate -- by an independent oracle -- both (a) the full-cohort AD table
bcftools would emit over ALL bams and (b) the per-group tiles it would emit over each BAM subset
(with the <*> non-ref rows split mode keeps). merge_tiles(tiles) must equal the full-cohort table
cell-for-cell, and pf_cnv.fws must score both identically. If the join's semantics ever drift from
"faithful to full cohort", this fails.
"""

import numpy as np
import pytest

from pf_cnv.fws import compute_fws, parse_ad_table
from pf_cnv.fws_merge import merge_tiles

SAMPLES = [f"s{i}" for i in range(6)]
GROUPS = [[0, 1, 2], [3, 4, 5]]  # two contiguous bam groups

# site := (shard, chrom, pos, ref, [per-sample {allele: count}])
# ref is 'A' throughout; alts drawn from C/G/T. Counts are the sample's own reads.
MODEL = [
    # 1) biallelic C; s1 hom-alt (0 ref), group B monomorphic-ref (fills come from its <*> row)
    ("shard_000", "Pf3D7_01_v3", 100, "A",
     [{"A": 30}, {"C": 25}, {"A": 15, "C": 15}, {"A": 20}, {"A": 18}, {"A": 22}]),
    # 2) novel alt per group: C only in group A (s0), G only in group B (s4) -> two keys, cross-fills
    ("shard_000", "Pf3D7_01_v3", 200, "A",
     [{"A": 10, "C": 10}, {"A": 20}, {"A": 19}, {"A": 17}, {"A": 9, "G": 9}, {"A": 21}]),
    # 3) group B ENTIRELY uncovered (no reads -> no <*> row); s2 uncovered inside covered group A
    ("shard_000", "Pf3D7_01_v3", 300, "A",
     [{"A": 12, "C": 12}, {"A": 25}, {}, {}, {}, {}]),
    # 4) monomorphic everywhere -> full cohort emits no row; merged must not contain it either
    ("shard_000", "Pf3D7_01_v3", 400, "A",
     [{"A": 20}, {"A": 20}, {"A": 20}, {"A": 20}, {"A": 20}, {"A": 20}]),
    # 5) multiallelic within group A (C in s0, G in s1); different shard exercises shard grouping
    ("shard_001", "Pf3D7_02_v3", 100, "A",
     [{"A": 8, "C": 12}, {"A": 7, "G": 13}, {"A": 20}, {"A": 15}, {"A": 16}, {"A": 14}]),
]


def _cell(counts, ref, alt):
    return f"{counts.get(ref, 0)},{counts.get(alt, 0)}"


def _full_cohort_rows():
    """What one mpileup over ALL bams -> norm -m- -> query would produce (minus <*>)."""
    rows = {}
    for _shard, chrom, pos, ref, counts in MODEL:
        listed = sorted({a for c in counts for a in c if a != ref and c[a] > 0})
        for alt in listed:
            rows[(chrom, str(pos), ref, alt)] = [_cell(counts[i], ref, alt) for i in range(len(SAMPLES))]
    return rows


def _write_tiles(tmp_path):
    """What per-group mpileup (split mode, <*> kept) would produce, one tile per (shard, group)."""
    paths = []
    # collect rows per (shard, gid)
    tiles = {}  # (shard, gid) -> list of "CHROM POS REF ALT ad..." lines
    for shard, chrom, pos, ref, counts in MODEL:
        for gid, members in enumerate(GROUPS):
            glisted = sorted({a for i in members for a in counts[i] if a != ref and counts[i][a] > 0})
            covered = any(sum(counts[i].values()) > 0 for i in members)
            key = (shard, gid)
            lines = tiles.setdefault(key, [])
            for alt in glisted:
                lines.append("\t".join([chrom, str(pos), ref, alt]
                                       + [_cell(counts[i], ref, alt) for i in members]))
            if covered:
                # <*> row: all group alts are 'listed', so the non-ref residual is 0 -> "ref,0"
                lines.append("\t".join([chrom, str(pos), ref, "<*>"]
                                       + [f"{counts[i].get(ref, 0)},0" for i in members]))
    for (shard, gid), lines in tiles.items():
        p = tmp_path / f"{shard}.g{gid:03d}.ad.tsv"
        hdr = "\t".join(["#samples"] + [SAMPLES[i] for i in GROUPS[gid]])
        p.write_text(hdr + "\n" + "\n".join(lines) + ("\n" if lines else ""))
        paths.append(str(p))
    return paths


def _merged_rows(tmp_path):
    rows = {}
    for row in merge_tiles(_write_tiles(tmp_path), SAMPLES):
        assert len(row) == 4 + len(SAMPLES)          # every sample present, always
        assert row[3] != "<*>"                        # <*> dropped from output
        rows[(row[0], row[1], row[2], row[3])] = row[4:]
    return rows


def test_merge_equals_full_cohort_cell_for_cell(tmp_path):
    full = _full_cohort_rows()
    merged = _merged_rows(tmp_path)
    assert merged == full  # exact key set AND every cell


def test_specific_corner_fills(tmp_path):
    merged = _merged_rows(tmp_path)
    # s4 carries a novel G, so at the C key its group didn't discover, it fills (ref=9, 0)
    assert merged[("Pf3D7_01_v3", "200", "A", "C")][4] == "9,0"
    # group B fully uncovered at 300 -> (0,0) for s3..s5; s2 uncovered inside group A -> (0,0)
    row300 = merged[("Pf3D7_01_v3", "300", "A", "C")]
    assert row300[3] == row300[4] == row300[5] == "0,0"
    assert row300[2] == "0,0"
    # monomorphic site emits nothing
    assert not any(k[:2] == ("Pf3D7_01_v3", "400") for k in merged)


def test_fws_identical_split_vs_full(tmp_path):
    full = tmp_path / "full.tsv"
    full.write_text("\n".join(
        "\t".join([c, p, r, a] + cells) for (c, p, r, a), cells in sorted(_full_cohort_rows().items())
    ) + "\n")
    merged = tmp_path / "merged.tsv"
    merged.write_text("\n".join(
        "\t".join([c, p, r, a] + cells) for (c, p, r, a), cells in sorted(_merged_rows(tmp_path).items())
    ) + "\n")

    rf, af = parse_ad_table(str(full), SAMPLES)
    rm, am = parse_ad_table(str(merged), SAMPLES)
    ff, nf = compute_fws(rf, af, min_depth=5, n_bins=5, min_pop_alt_samples=1)
    fm, nm = compute_fws(rm, am, min_depth=5, n_bins=5, min_pop_alt_samples=1)
    np.testing.assert_array_equal(np.nan_to_num(ff), np.nan_to_num(fm))
    np.testing.assert_array_equal(nf, nm)


def test_missing_header_is_rejected(tmp_path):
    bad = tmp_path / "shard_000.g000.ad.tsv"
    bad.write_text("Pf3D7_01_v3\t100\tA\tC\t10,5\t8,2\t9,1\n")  # no #samples line
    with pytest.raises(ValueError, match="#samples"):
        list(merge_tiles([str(bad)], SAMPLES))


def test_single_group_equals_full_cohort(tmp_path):
    """One group holding ALL samples per shard -- the degenerate case fws_bam_batch produces whenever
    the cohort is <= the batch size (the default path for small cohorts). No cross-fill is ever needed
    and the <*> rows are dropped, so the merge must still equal the full-cohort table cell-for-cell."""
    all_idx = list(range(len(SAMPLES)))
    tiles = {}  # shard -> lines
    for shard, chrom, pos, ref, counts in MODEL:
        listed = sorted({a for i in all_idx for a in counts[i] if a != ref and counts[i][a] > 0})
        covered = any(sum(counts[i].values()) > 0 for i in all_idx)
        lines = tiles.setdefault(shard, [])
        for alt in listed:
            lines.append("\t".join([chrom, str(pos), ref, alt] + [_cell(counts[i], ref, alt) for i in all_idx]))
        if covered:
            lines.append("\t".join([chrom, str(pos), ref, "<*>"] + [f"{counts[i].get(ref, 0)},0" for i in all_idx]))
    paths = []
    for shard, lines in tiles.items():
        p = tmp_path / f"{shard}.g0000.ad.tsv"
        p.write_text("\t".join(["#samples"] + SAMPLES) + "\n" + "\n".join(lines) + ("\n" if lines else ""))
        paths.append(str(p))
    merged = {(r[0], r[1], r[2], r[3]): r[4:] for r in merge_tiles(paths, SAMPLES)}
    assert merged == _full_cohort_rows()
