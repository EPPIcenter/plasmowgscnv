"""The house coordinate rule: every REPORTED coordinate is 0-based half-open."""

from pf_cnv.coords import interval0, pos0


def test_a_point_converts_the_ordinary_way():
    assert pos0(1) == 0 and pos0(957890) == 957889


def test_a_point_is_clamped_at_zero():
    # a 1-based coordinate is never 0, but a malformed asset row must not produce a negative BED
    assert pos0(0) == 0


def test_only_the_start_of_an_interval_moves():
    """1-based inclusive [s, e] covers the same bases as 0-based half-open [s-1, e).

    Subtracting from BOTH ends is the common mistake and silently shortens every interval by a
    base; the length check below is what catches it.
    """
    start, end = interval0(957890, 962149)
    assert (start, end) == (957889, 962149)
    assert end - start == 962149 - 957890 + 1, "half-open span must equal the inclusive length"


def test_the_gcnv_bin_and_the_naivecov_window_land_on_the_same_axis():
    # the regression this rule exists for: GATK reports a bin as 1-based 710020-710519 and mosdepth
    # reports the window containing it as 0-based 710019-..., which look like different places.
    assert interval0(710020, 710519)[0] == 710019
