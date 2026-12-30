"""Reported spans are 0-based half-open, although the curated assets they come from are 1-based."""

import csv

import pysam
import pytest

from pf_cnv import amplicon, faceaway, genotype, microdup

CHROM = "chr1"


def _rows(fn):
    with open(fn, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _bam(path, reads, contigs=((CHROM, 50000), ("chr2", 50000))):
    """Write an indexed BAM of 100 bp reads: (pos, reverse, mate_tid, mate_pos, mate_reverse)."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": size} for n, size in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for i, (pos, rev, mate_tid, mate_pos, mate_rev) in enumerate(sorted(reads)):
            a = pysam.AlignedSegment(bam.header)
            a.query_name, a.query_sequence, a.cigarstring = f"r{i}", "A" * 100, "100M"
            a.reference_id, a.reference_start, a.mapping_quality = 0, pos, 60
            a.next_reference_id, a.next_reference_start = mate_tid, mate_pos
            a.is_paired, a.is_reverse, a.mate_is_reverse = True, rev, mate_rev
            bam.write(a)
    pysam.index(str(path))
    return str(path)


@pytest.fixture
def scores_inputs(tmp_path):
    bp = tmp_path / "tandem.tsv"
    bp.write_text("target_gene\tchrom\tbreakpoint_id\tbreakpoint_name\tfirst_breakpoint_start\t"
                  f"second_breakpoint_end\tuse\nG1\t{CHROM}\tb1\tdup_1\t1001\t3000\t1\n")
    dcr = tmp_path / "s.dCR.tsv"
    dcr.write_text("CONTIG\tSTART\tEND\tLINEAR_COPY_RATIO\n" + "".join(
        f"{CHROM}\t{a}\t{a + 499}\t{2.0 if 1001 <= a < 3000 else 1.0}\n"
        for a in range(1, 49000, 500)))
    return tmp_path, bp, dcr


def test_both_writers_of_amplicon_scores_agree_and_are_zero_based(scores_inputs):
    tmp, bp, dcr = scores_inputs
    regions = tmp / "regions.tsv"
    regions.write_text("gene\tchrom\tgene_start\tgene_end\tcall_start\tcall_end\tcall_type\n"
                       f"G1\t{CHROM}\t1501\t2500\t1001\t3000\tdup\n")
    segs = tmp / "segs.tsv"
    segs.write_text(f"{CHROM}\t1\t49000\t1\t3000\t50\t98\n")
    genotype.main(["--sample", "s", "--segments", str(segs), "--dcr", str(dcr),
                   "--call-regions", str(regions), "--breakpoints-tandem", str(bp),
                   "--out", str(tmp / "gt.tsv"), "--out-amplicon", str(tmp / "a.tsv")])
    amplicon.main(["--sample", "s", "--dcr", str(dcr), "--breakpoints-tandem", str(bp),
                   "--out", str(tmp / "b.tsv")])
    assert (tmp / "a.tsv").read_text() == (tmp / "b.tsv").read_text()
    row, = _rows(tmp / "a.tsv")
    assert (row["start"], row["end"], row["span_bp"]) == ("1000", "3000", "2000")


def test_microdup_reports_a_zero_based_span(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(f">{CHROM}\n" + "A" * 50000 + "\n")
    pysam.faidx(str(fa))
    bam = _bam(tmp_path / "s.bam", [(p, False, 0, p, True) for p in range(0, 49000, 20)])
    region = {"name": "u", "gene": "G1", "chrom": CHROM, "start": 20001, "end": 20500,
              "flank_start": 10000, "flank_end": 30000, "junction_tol": 60}
    r = microdup.analyze(bam, str(fa), "s", region)
    assert (r.dup_start, r.dup_end, r.span_bp) == (20000, 20500, 500)


# ------------------------------------------------ a mate must be on the same chromosome


def test_everted_pairs_need_the_mate_on_the_same_chromosome(tmp_path):
    bam = _bam(tmp_path / "s.bam", [(1100, True, 0, 9500, False), (1110, True, 1, 9500, False)])
    _p, n, total = faceaway.calc_proportion_faceaway(pysam.AlignmentFile(bam), CHROM,
                                                     (1000, 1600), (9000, 9600))
    assert (n, total) == (1, 2)


@pytest.mark.parametrize("direction, reverse", [("forward", False), ("reverse", True)])
def test_same_direction_pairs_need_the_mate_on_the_same_chromosome(tmp_path, direction, reverse):
    bam = _bam(tmp_path / "s.bam", [(1100, reverse, 0, 9500, reverse),
                                    (1110, reverse, 1, 9500, reverse)])
    _p, n, total = faceaway.calc_proportion_same_direction(
        pysam.AlignmentFile(bam), CHROM, (1000, 1600), (9000, 9600), direction)
    assert (n, total) == (1, 2)
