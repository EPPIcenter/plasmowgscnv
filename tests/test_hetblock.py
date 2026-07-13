"""hetblock unit tests: strand-bias verdict (against the §7 archetype), block finding, CN."""

from pf_cnv.hetblock import (
    copy_number_from_vaf,
    find_block,
    strand_bias_verdict,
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


def test_copy_number_from_vaf():
    assert copy_number_from_vaf(0.50) == 2
    assert copy_number_from_vaf(0.33) == 3
    assert copy_number_from_vaf(0.67) == 3
    assert copy_number_from_vaf(0.25) == 4
