"""microdup: sub-kilobase tandem duplications.

The properties worth pinning are the ones that make this different from every footprint tool: a
clipped read only counts as a junction when its clipped bases actually MATCH the opposite edge (raw
clip pileups at GCH1 are just as strong in non-carriers at two repeat boundaries), and the cohort
stage must abandon its neutral null exactly when carriers become the majority rather than quietly
taking the duplicated state as baseline.
"""

import pytest

from pf_cnv import microdup, microdup_cohort


# ---------------------------------------------------------------- edges


def _flat(start, end, level):
    return {p: level for p in range(start, end + 1)}


def test_step_ratios_finds_a_plateau_between_two_edges():
    cov = _flat(1000, 3000, 10)
    cov.update(_flat(1900, 2100, 30))                     # a 200 bp segment at 3x
    inside, up, down = microdup.step_ratios(cov, 1900, 2100, pad=20, edge=100)
    assert inside == 30
    assert up == pytest.approx(3.0)
    assert down == pytest.approx(3.0)


def test_step_ratios_pad_keeps_the_OUTSIDE_window_off_the_ramp():
    """A depth step is never sharper than a read span, so each edge is a ramp. The plateau median
    barely notices (a median is robust), but an outside window that abuts the ramp reads ELEVATED
    and deflates the step -- which is what `pad` actually protects."""
    cov = _flat(1000, 3000, 10)
    for i, p in enumerate(range(1830, 1900)):             # ramp leading into the left edge
        cov[p] = 10 + i * 0.28
    cov.update(_flat(1900, 2100, 30))
    unpadded = microdup.step_ratios(cov, 1900, 2100, pad=0, edge=60)[1]
    padded = microdup.step_ratios(cov, 1900, 2100, pad=80, edge=60)[1]
    assert padded > unpadded, "an outside window sitting on the ramp understates the step"
    assert padded == pytest.approx(3.0)


def test_step_ratios_reports_no_step_on_flat_coverage():
    cov = _flat(1000, 3000, 12)
    inside, up, down = microdup.step_ratios(cov, 1900, 2100, pad=20, edge=100)
    assert up == pytest.approx(1.0) and down == pytest.approx(1.0)


def test_step_ratios_survives_a_zero_flank_without_dividing_by_zero():
    cov = _flat(1000, 3000, 0)
    cov.update(_flat(1900, 2100, 25))
    _, up, down = microdup.step_ratios(cov, 1900, 2100, pad=20, edge=100)
    assert up == float("inf") and down == float("inf")


# ---------------------------------------------------------------- junction sequence


def test_junction_match_requires_the_clipped_bases_to_match_the_other_edge():
    """This is the whole point: at GCH1 two repeat boundaries carry 19-23 clipped reads per sample
    in carriers AND non-carriers. Only the sequence check separates them from the real junction."""
    right_edge = "ACGTACGTGGTAATCTATAAATATATATCCA"
    head_from_junction = "TTTTGGTAATCTATAAATATATATCCA"      # ends where the segment ends
    head_from_elsewhere = "TTTTTTTTTTTTTTTTTTTTTTTTTTT"
    assert microdup._suffix_match(head_from_junction, right_edge, 15) >= 15
    assert microdup._prefix_match("GGGGGGGG", right_edge, 15) == 0
    assert microdup._suffix_match(head_from_elsewhere, right_edge, 15) == 0


def test_prefix_match_reads_the_other_direction():
    left_edge = "ATATATATATTATTTATGGATGTATAGTTTACT"
    tail_continuing_into_the_next_copy = "ATATATATATTATTTATGGATG" + "CCCC"
    assert microdup._prefix_match(tail_continuing_into_the_next_copy, left_edge, 15) >= 15


# ---------------------------------------------------------------- cohort null


def _jit(x, i):
    """A hair of variation: real cohorts are never exactly constant, and a test that is hides
    whether the spread floor is doing its job."""
    return round(x * (1 + ((i % 7) - 3) * 0.004), 5)


def _row(sample, call, ratio, junc=0):
    return {"sample": sample, "name": "F", "likely_call": call, "ratio": ratio,
            "n_junction": junc, "reason": "", "step_up": 2.0, "step_down": 2.0,
            "inside_depth": 30.0, "flank_depth": 30.0, "n_clipped_edge": junc}


def test_cohort_uses_the_neutral_null_when_neutrals_are_plentiful():
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(40)]
    rows += [_row(f"c{i}", "likely_dup", 1.00, junc=5) for i in range(5)]
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    assert out[0]["null_source"] == microdup_cohort.FALLBACK_NEUTRAL
    assert out[0]["baseline_ratio"] == pytest.approx(0.50, abs=0.02)
    assert not out[0]["baseline_copies_uncertain"]
    assert {r["final_call"] for r in out if r["sample"].startswith("c")} == {"dup"}


def test_cohort_falls_back_when_carriers_are_the_majority():
    """95% prevalence: the neutral set is too small AND too suspect to define a baseline."""
    rows = [_row(f"c{i}", "likely_dup", _jit(1.00, i), junc=5) for i in range(95)]
    rows += [_row(f"n{i}", "likely_neutral", 0.50) for i in range(5)]
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    assert out[0]["null_source"] == microdup_cohort.FALLBACK_MODE
    assert out[0]["baseline_copies_uncertain"] is True
    assert out[0]["implied_prevalence"] == pytest.approx(0.95, abs=0.01)


def test_fallback_lets_junction_reads_arbitrate():
    """Above ~90% prevalence the lowest mode may itself be the 2-copy state, so depth alone cannot
    settle a call and the junction count is the only signal that still means what it says."""
    rows = [_row(f"c{i}", "likely_dup", _jit(1.00, i), junc=6) for i in range(95)]
    rows += [_row(f"n{i}", "likely_neutral", _jit(1.00, i), junc=0) for i in range(5)]
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    by = {r["sample"]: r for r in out}
    assert by["c0"]["final_call"] in ("dup", "dup_tentative")
    assert by["n0"]["final_call"] == "no_dup", "no junction and no elevation is not a duplication"


def test_high_prevalence_threshold_is_what_triggers_the_fallback_not_just_count():
    """Plenty of neutrals in absolute terms, but they are 8% of the cohort -- still not trusted."""
    rows = [_row(f"c{i}", "likely_dup", _jit(1.00, i), junc=5) for i in range(400)]
    rows += [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(35)]
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    assert out[0]["n_neutral"] == 35 >= 15
    assert out[0]["null_source"] == microdup_cohort.FALLBACK_MODE


def test_unusable_samples_never_reach_a_call_or_the_null():
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(20)]
    rows.append(_row("bad", "unusable", float("nan")))
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    bad = [r for r in out if r["sample"] == "bad"][0]
    assert bad["final_call"] == "no_call"
    assert bad["cohort_n"] == 20, "an unusable sample must not count toward the cohort"


def test_both_signals_required_for_a_confident_call():
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(40)]
    rows.append(_row("depth_only", "ambiguous", 1.00))        # elevated, no junction
    rows.append(_row("junction_only", "likely_dup", 0.50, junc=4))   # junction, not elevated
    out = {r["sample"]: r for r in microdup_cohort.score_group(
        rows, min_neutrals=15, high_prev=0.90, z_call=4.0, min_junction=2)}
    assert out["depth_only"]["final_call"] == "dup_tentative"
    assert out["junction_only"]["final_call"] == "dup_tentative"


def test_lowest_mode_finds_the_single_copy_level_under_a_carrier_majority():
    import random
    rng = random.Random(7)
    vals = [rng.gauss(1.0, 0.08) for _ in range(30)] + [rng.gauss(2.0, 0.16) for _ in range(70)]
    est = microdup_cohort.lowest_mode(vals)
    if est is None:
        pytest.skip("scipy not available")
    assert 0.85 <= est <= 1.15, f"lowest mode {est} should track the single-copy level"


def test_small_cohort_uses_its_few_neutrals_rather_than_no_baseline_at_all():
    """A 15-sample cluster with 12 neutrals is below --min-neutrals AND below what the mode
    estimator needs (~20). Seen on real data: it fell through to no baseline at all and every call
    rested on junction reads. A handful of verified negatives beats nothing."""
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(12)]
    rows += [_row(f"c{i}", "likely_dup", _jit(1.00, i), junc=5) for i in range(3)]
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    assert out[0]["null_source"] == microdup_cohort.FALLBACK_FEW_NEUTRALS
    assert out[0]["baseline_ratio"] == pytest.approx(0.50, abs=0.02)
    assert out[0]["baseline_copies_uncertain"] is False, \
        "these are per-sample-verified negatives, not a lowest-mode guess"
    assert {r["final_call"] for r in out if r["sample"].startswith("c")} == {"dup"}
