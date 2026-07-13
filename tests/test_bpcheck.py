"""bpcheck must catch the PfMDR1_dup_5 transposition class and pass clean files."""

import textwrap

from pf_cnv import bpcheck
from pf_cnv.breakpoints import read_tandem

TANDEM_HEADER = (
    "chrom\tfirst_breakpoint_start\tfirst_breakpoint_end\t"
    "second_breakpoint_start\tsecond_breakpoint_end\tstart_gene_id\tend_gene_id\t"
    "breakpoint_name\tbreakpoint_id\ttarget_gene\tuse\tnote"
)


def _write(tmp_path, rows):
    p = tmp_path / "tandem.tsv"
    p.write_text(TANDEM_HEADER + "\n" + "\n".join(rows) + "\n")
    return p


def test_detects_transposition(tmp_path):
    # second_breakpoint_end (865428) < second_breakpoint_start (965409): the real typo
    row = "Pf3D7_05_v3\t953961\t953982\t965409\t865428\tg1\tg2\tname\tPfMDR1_dup_5\tMDR1\t1\t"
    problems = bpcheck.check(_write(tmp_path, [row]), None)
    assert any("PfMDR1_dup_5" in m and "865428" in m for m in problems)


def test_clean_file_passes(tmp_path):
    row = "Pf3D7_07_v3\t398869\t398898\t421765\t421808\tg1\tg2\tSCO1\tCRT_dup_1\tCRT\t1\t"
    assert bpcheck.check(_write(tmp_path, [row]), None) == []


def test_duplicate_id_flagged(tmp_path):
    r = "Pf3D7_07_v3\t398869\t398898\t421765\t421808\tg1\tg2\tn\tCRT_dup_1\tCRT\t1\t"
    problems = bpcheck.check(_write(tmp_path, [r, r]), None)
    assert any("duplicate breakpoint_id" in m for m in problems)


def test_non_ascending_breakpoints_flagged(tmp_path):
    # second_breakpoint_start (390000) before first (398869)
    row = "Pf3D7_07_v3\t398869\t398898\t390000\t390100\tg1\tg2\tn\tX\tCRT\t1\t"
    problems = bpcheck.check(_write(tmp_path, [row]), None)
    assert any("not ascending" in m for m in problems)


def test_missing_column_raises(tmp_path):
    p = tmp_path / "bad.tsv"
    p.write_text("chrom\tfirst_breakpoint_start\n" "Pf3D7_07_v3\t1\n")
    try:
        read_tandem(p)
        assert False, "expected ValueError for missing columns"
    except ValueError as e:
        assert "missing required column" in str(e)
