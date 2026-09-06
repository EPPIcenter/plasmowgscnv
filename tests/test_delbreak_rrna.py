"""chr05/chr07 A-type rRNA rearrangement caller (05-/07++).

Grounded in the 96 TARE1-typed samples: every observed break falls at one of six catalogued
positions in a 27.6 kb window, split into class A (1,091,789 -- nothing duplicated, 18 samples) and
class B (a ~22-29 kb duplication of PF3D7_0726100 / FIKK7.1 / PMS1, 78 samples).
"""

import pytest

from pf_cnv.delbreak_rrna import (
    CHR07_ANCHOR,
    CHR07_MIN_DUP_SPAN,
    CHR07_KNOWN_BREAKS,
    CHR07_MIN_DUP_SPAN,
    choose_extent,
    classify,
)

ANCHOR = CHR07_ANCHOR[1]


class FakeBam:
    """Depth is `dup_depth` from the anchor to `true_end`, `base_depth` after it."""

    def __init__(self, true_end, base_depth=50.0, dup_depth=100.0):
        self.true_end, self.base, self.dup = true_end, base_depth, dup_depth

    def count_coverage(self, chrom, start, end):
        n = max(0, end - start)
        # count_coverage returns four per-base arrays (A/C/G/T); put it all in one
        a = [(self.dup if start + i < self.true_end else self.base) for i in range(n)]
        z = [0] * n
        return a, z, z, z


def _extent(true_end, **kw):
    return choose_extent(FakeBam(true_end), "Pf3D7_07_v3", ANCHOR, 50.0, bin_size=2000, **kw)


# --------------------------------------------------------------------------- #
# extent search: fixed left edge, catalogued right edges
# --------------------------------------------------------------------------- #
def test_picks_the_modal_catalogued_break():
    # 1,116,355 carries 59 of 96 typed samples
    end, ratio, _cov, src = _extent(1116355)
    assert end == 1116355 and src == "catalogued" and ratio == pytest.approx(2.0, abs=0.1)


@pytest.mark.parametrize("b", [b for b in CHR07_KNOWN_BREAKS if b - ANCHOR > CHR07_MIN_DUP_SPAN])
def test_every_class_b_break_is_recovered(b):
    end, ratio, _cov, src = _extent(b)
    assert src == "catalogued" and ratio >= 1.5
    # the estimate lands on the true break, or on the neighbouring catalogued one
    assert abs(end - b) <= 2500


def test_a_window_running_past_the_break_is_not_preferred():
    # The shortest class-B candidate: every longer window overruns it, and the step statistic must
    # still land here rather than on the plateau of equally-2x shorter windows.
    true = 1112832
    end, _r, _c, _s = _extent(true)
    assert end == true


def test_no_duplication_yields_no_extent():
    end, ratio, _cov, src = _extent(ANCHOR)   # flat coverage everywhere
    assert src == "none" and end == 0 and ratio == 0.0


def test_a_break_too_close_to_the_rrna_is_never_scored_as_an_extent():
    # the 1,091,789 break leaves 1.4 kb duplicated -- shorter than one coverage bin, so its "ratio"
    # would be noise and it must not be a candidate
    near = CHR07_KNOWN_BREAKS[0]
    assert near - ANCHOR <= CHR07_MIN_DUP_SPAN
    end, _r, _c, src = _extent(near)
    assert src == "none" and end != near


def test_an_uncatalogued_break_makes_the_catalogue_DECLINE_rather_than_guess():
    # A real break past every catalogued position leaves each candidate's flank still inside the
    # duplication, so no candidate shows a step and the search abstains. That is the point of
    # differencing: a plateau-only statistic would have confidently returned a wrong catalogued
    # break instead.
    uncatalogued = 1131000
    end, _r, _c, src = _extent(uncatalogued)
    assert src == "none" and end == 0


def test_free_scan_picks_up_what_the_catalogue_declined():
    end, ratio, _c, src = choose_extent(
        FakeBam(1131000), "Pf3D7_07_v3", ANCHOR, 50.0, bin_size=2000,
        scan_to=1140000, scan_step=2000)
    assert src == "scanned" and ratio >= 1.5
    assert abs(end - 1131000) <= 2500


def test_the_scan_is_not_reached_when_a_catalogued_break_fits():
    end, _r, _c, src = choose_extent(
        FakeBam(1116355), "Pf3D7_07_v3", ANCHOR, 50.0, bin_size=2000,
        scan_to=1140000, scan_step=2000)
    assert src == "catalogued" and end == 1116355


# --------------------------------------------------------------------------- #
# classification: coverage AND mechanism, per the delbreak contract
# --------------------------------------------------------------------------- #
def test_class_b_called_on_depletion_plus_duplication():
    present, rtype, status, region = classify(0.02, 2.0, 1116355, tare1=0)
    assert present and rtype == "Chromosome 5/7 recombination" and status == "called"
    assert "1116355 duplicated" in region


def test_tare1_plus_depletion_of_the_same_segment_is_AMBIGUOUS():
    # TARE1 caps a duplication, so the same reads cannot also mark that segment's absence. Finding
    # both is a contradiction and must not be resolved in favour of either.
    present, rtype, status, _r = classify(0.02, 0.0, 0, tare1=4, chr07_del_ratio=0.3)
    assert not present and rtype == ""
    assert status.startswith("ambiguous") and "contradictory" in status


def test_chr07_depletion_alone_is_not_a_called_pattern():
    # 05-/07- is not what this caller calls; it is also what a degraded library looks like, and the
    # reciprocal 05+/07- has been seen once ever (FCR3, the S-type counterpart).
    present, _t, status, _r = classify(0.02, 0.0, 0, tare1=0, chr07_del_ratio=0.3)
    assert not present and status == "indeterminate (chr07 segment depleted, not a called pattern)"


def test_tare1_without_a_measurable_duplication_is_still_a_call():
    # the 1,091,789 break leaves 1.4 kb duplicated -- shorter than a coverage bin. TARE1 is specific
    # to telomere healing, so it carries the mechanism alone.
    present, rtype, status, region = classify(0.02, 0.0, 0, tare1=5, chr07_del_ratio=1.0)
    assert present and status == "called"
    assert rtype.endswith("(minimal duplication)") and "too short to measure" in region


def test_the_minimal_call_still_needs_the_chr05_arm_gone():
    present, _t, _s, _r = classify(0.9, 0.0, 0, tare1=5, chr07_del_ratio=1.0)
    assert not present


def test_a_confirmed_call_records_whether_the_tare1_cap_was_seen():
    _p, _t, _s, with_cap = classify(0.02, 2.0, 1118221, tare1=7, chr07_del_ratio=2.0)
    _p, _t, _s, without = classify(0.02, 2.0, 1118221, tare1=0, chr07_del_ratio=2.0)
    assert "TARE1 cap (7 reads)" in with_cap and "no TARE1 cap seen" in without


def test_depletion_with_no_mechanism_is_indeterminate_not_negative():
    present, rtype, status, _r = classify(0.02, 0.0, 0, tare1=0)
    assert not present and rtype == ""
    assert status.startswith("indeterminate")


def test_intact_chr05_is_a_confident_negative():
    present, rtype, status, _r = classify(0.95, 0.0, 0, tare1=0)
    assert not present and rtype == "" and status == "called"


def test_core_filtered_bam_is_uncallable_by_provenance():
    present, _t, status, region = classify(0.0, 0.0, 0, tare1=9, subtelomere_covered=False)
    assert not present and status.startswith("uncallable")
    assert "absent from this BAM" in region


def test_duplication_without_depletion_is_not_the_rearrangement():
    # chr07 elevation alone is some other event: the chr05 arm must be gone
    present, rtype, _s, _r = classify(0.9, 2.2, 1116355, tare1=3)
    assert not present and rtype == ""


# --------------------------------------------------------------------------- #
# PfKH02 -- the assembly-confirmed case, used as the geometry regression
# --------------------------------------------------------------------------- #
class KH02Bam(FakeBam):
    """PfKH02's chr07 geometry: duplicated to 1,118,221, single-copy after it.

    Ground truth from the assembly (PfKH02.fasta): PfKH02_05 runs 3D7 chr05 37,148-1,296,711, then
    3D7 chr07 1,083,233-1,118,221 at 98.4% identity, then a TARE1 cap; PfKH02_07 is intact across
    the same span. So the segment is present twice and its right edge is 1,118,221.
    """

    def __init__(self):
        super().__init__(true_end=1118221)


def test_pfkh02_extent_matches_its_assembly():
    end, ratio, _cov, src = choose_extent(
        KH02Bam(), "Pf3D7_07_v3", ANCHOR, 50.0, bin_size=2000)
    assert src == "catalogued"
    assert end == 1118221, (
        "must not drift to the neighbouring catalogued break at 1,119,418 -- a whole-window "
        "median cannot feel the 1.2 kb overrun, which is why the edge statistic is local")
    assert ratio >= 1.5


def test_the_neighbouring_break_is_genuinely_rejected_not_merely_untied():
    """1,118,221 must beat 1,119,418 on the statistic, at every bin size."""
    from pf_cnv.delbreak_rrna import CHR07_KNOWN_BREAKS
    assert 1119418 in CHR07_KNOWN_BREAKS          # it IS a candidate
    for bs in (2000, 1000, 500):
        end, _r, _c, _s = choose_extent(KH02Bam(), "Pf3D7_07_v3", ANCHOR, 50.0, bin_size=bs)
        assert end == 1118221, f"bin_size={bs} drifted to {end}"


# --------------------------------------------------------------------------- #
# threshold calibration (2204 samples, 107 known carriers -- run A)
# --------------------------------------------------------------------------- #
def test_minimal_call_needs_more_than_one_tare1_read():
    """`tare1 >= 1` was far too lenient: 774 of 2097 non-carriers carry >=1 TARE1 read, so a call
    resting on TARE1 alone must clear a real bar. The 19 known minimal-duplication carriers have
    3,6,6,13,15,17,54..194 reads, so 3 keeps every one of them."""
    # 2 reads: below the bar, and nothing measurably duplicated -> not a call
    present, _t, status, _r = classify(0.02, 0.0, 0, tare1=2, chr07_del_ratio=1.0)
    assert not present
    # and it must say WHY -- "below the bar" is different from "no mechanism", since these are the
    # samples a recalibration would move
    assert "below the 3-read bar" in status
    # 3 reads: the calibrated floor -- the weakest known carrier
    present, rtype, _s, _r = classify(0.02, 0.0, 0, tare1=3, chr07_del_ratio=1.0)
    assert present and rtype.endswith("(minimal duplication)")


def test_the_tare1_bar_does_not_gate_a_measurable_duplication():
    # 87 of the 107 known carriers are carried by the chr07 duplication; 5 have ZERO TARE1 and 4 of
    # those were still correctly called. TARE1 must stay decoration on that path.
    present, rtype, _s, region = classify(0.02, 2.2, 1116355, tare1=0, chr07_del_ratio=2.2)
    assert present and rtype == "Chromosome 5/7 recombination"
    assert "no TARE1 cap seen" in region


def test_chr05_gate_admits_a_fully_deleted_arm():
    # ratio EXACTLY 0.0 is the commonest carrier value; a falsy-zero bug in analysis code once hid
    # 33 of 107 carriers, so pin the boundary behaviour here.
    for r in (0.0, 0.05, 0.10):
        present, _t, _s, _r = classify(r, 2.0, 1116355, tare1=5, chr07_del_ratio=2.0)
        assert present, f"chr05 ratio {r} must pass the gate"
    present, _t, _s, _r = classify(0.11, 2.0, 1116355, tare1=5, chr07_del_ratio=2.0)
    assert not present, "0.11 is above the calibrated del_frac 0.10"


# --------------------------------------------------------------------------- #
# per-sample data failures are REPORTED, never fatal
# --------------------------------------------------------------------------- #
def test_a_bam_missing_the_contigs_is_uncallable_not_a_crash():
    """One sample aligned to a different reference must not kill a 2,000-sample run.

    The failure is deterministic, so `errorStrategy = retry` would only burn attempts before taking
    the run down -- the same shape as the Delly library-parameter failure. It reports instead, and
    reports as UNCALLABLE so the sample never reads as a confident negative.
    """
    from pf_cnv.delbreak_rrna import analyze

    class NoContigs:
        references = ("Pf3D7_01_v3",)
        def __enter__(self): return self
        def __exit__(self, *a): return False

    import pf_cnv.delbreak_rrna as m
    real = m.pysam.AlignmentFile
    m.pysam.AlignmentFile = lambda *a, **k: NoContigs()
    try:
        res = analyze("x.bam", "S1")
    finally:
        m.pysam.AlignmentFile = real
    assert res.sample == "S1" and res.rearrangement_present is False
    assert res.call_status.startswith("uncallable")
    assert "Pf3D7_05_v3" in res.breakpoint_region or "Pf3D7_07_v3" in res.breakpoint_region
    assert res.subtelomere_covered is False
