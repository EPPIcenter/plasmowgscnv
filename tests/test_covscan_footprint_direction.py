"""Best-footprint selection must respect the locus direction, not just |z|."""

import pytest


def _pref(gene, z):
    """Mirror of the selection key in covscan.main (rows are tuples; index 2 gene, 8 z)."""
    want_dup = not gene.lower().startswith("hrp")
    return (1 if (z > 0) == want_dup else 0, abs(z))


def _best(gene, zs):
    return max(zs, key=lambda z: _pref(gene, z))


def test_a_strong_depletion_does_not_win_at_a_duplication_locus():
    # |−9| > |4|, so an abs()-ranked selection picks the depletion and the dup row then reads as
    # covscan-against at a locus that is genuinely amplified.
    assert _best("MDR1", [4.0, -9.0]) == 4.0


def test_a_strong_elevation_does_not_win_at_a_deletion_locus():
    assert _best("hrp3", [-3.0, 8.0]) == -3.0


def test_within_the_right_direction_the_strongest_still_wins():
    assert _best("MDR1", [2.0, 7.5, 3.1]) == 7.5
    assert _best("hrp2", [-2.0, -7.5, -3.1]) == -7.5


def test_when_every_footprint_points_the_wrong_way_the_strongest_is_still_reported():
    """Not silence: the row must still show covscan disagreeing, so the sample keeps its line."""
    assert _best("MDR1", [-2.0, -6.0]) == -6.0
