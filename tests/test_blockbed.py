"""The shared blocks/*.bed schema."""
import pytest

from pf_cnv import blockbed

# gene CRT sits at 403222-406317 inside a call window 363968-442800
REGIONS = [("CRT", "c7", 363968, 442800, 403222, 406317),
           ("plasmepsin2", "c14", 281034, 365020, 293471, 294832),
           ("plasmepsin3", "c14", 281034, 365020, 297468, 298823)]


def test_shared_prefix_is_identical_across_lines():
    """Fields 1-5 must be readable without knowing which file the line came from."""
    a = blockbed.name("S1", "CRT", "dup", 400000, 410000, 403222, 406317, "cn=2", "qs=106")
    b = blockbed.name("S1", "CRT", "het_block", 400000, 410000, 403222, 406317, "nsites=21",
                      "subthreshold=none")
    ta, tb = a.split("|"), b.split("|")
    assert len(ta) == len(tb) == 7
    assert ta[:2] == tb[:2] and ta[3:5] == tb[3:5]
    assert ta[3] == "overlaps_gene=TRUE" and ta[4] == "len=10000"


def test_overlaps_not_spans():
    """A block starting halfway through the gene still counts -- that is the whole point of
    preferring overlaps_gene to covers_gene."""
    half = blockbed.name("S1", "CRT", "het_block", 405000, 420000, 403222, 406317, "a=1", "b=2")
    assert "overlaps_gene=TRUE" in half
    past = blockbed.name("S1", "CRT", "del", 406317, 420000, 403222, 406317, "a=1", "b=2")
    assert "overlaps_gene=FALSE" in past, "abutting the gene end is not overlap (half-open)"


def test_block_outside_every_window_is_labelled():
    got = list(blockbed.rows("S1", "c7", 10, 20, "dup", REGIONS, "pe=5", "sr=3", 8))
    assert len(got) == 1
    assert got[0][3].split("|")[1] == blockbed.OUTSIDE
    assert "overlaps_gene=FALSE" in got[0][3]


def test_adjacent_genes_emit_one_row_each():
    """plasmepsin2/3 share a call window; one row per locus keeps grouping trivial."""
    got = list(blockbed.rows("S1", "c14", 290000, 300000, "dup", REGIONS, "nwin=9", "novel=FALSE", 9))
    assert [r[3].split("|")[1] for r in got] == ["plasmepsin2", "plasmepsin3"]
    assert all(len(r[3].split("|")) == 7 for r in got)


def test_len_is_the_block_length():
    got = list(blockbed.rows("S1", "c7", 400000, 400500, "del", REGIONS, "a=1", "b=2", 1))
    assert "len=500" in got[0][3]
