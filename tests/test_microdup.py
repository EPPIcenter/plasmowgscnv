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
    """And the two halves are NOT interchangeable: the per-sample signal alone downgrades to
    `dup_tentative`, but depth alone can only ever reach `ambiguous`."""
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(40)]
    rows.append(_row("depth_only", "ambiguous", 1.00))        # elevated, no junction
    rows.append(_row("junction_only", "likely_dup", 0.50, junc=4))   # junction, not elevated
    out = {r["sample"]: r for r in microdup_cohort.score_group(
        rows, min_neutrals=15, high_prev=0.90, z_call=4.0, min_junction=2)}
    assert out["depth_only"]["final_call"] == "ambiguous"
    assert out["junction_only"]["final_call"] == "dup_tentative"


def test_depth_alone_never_reaches_a_dup_call():
    """THE WHOLE-GENE AMPLICON LEAK. A neighbouring amplification that covers this unit AND both
    step windows, while its own breakpoints fall outside the flank windows, leaves the steps at
    ~1.0 and doubles the ratio -- so the sample looks strongly elevated with no structural evidence
    at all. Measured on the global 602 cohort: a z-only rule promoted 10 such samples (zero
    junction reads, median copy_ratio 2.95, z 5.49) to `dup_tentative`, and Pf8-confirmed GCH1
    gene-dup carriers were promoter-called at 18.6% vs 10.9% of gene-negatives. Demoting z-only to
    `ambiguous` took that to 0 of 43."""
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(40)]
    # a textbook whole-gene-amplicon victim: flat steps, no junction, ratio doubled
    hit = _row("gene_amplicon", "likely_neutral", 1.00, junc=0)
    hit["step_up"], hit["step_down"] = 1.02, 0.98
    rows.append(hit)
    out = {r["sample"]: r for r in microdup_cohort.score_group(
        rows, min_neutrals=15, high_prev=0.90, z_call=4.0, min_junction=2)}
    got = out["gene_amplicon"]
    assert got["z"] >= 4.0, "the depth really is elevated -- that is the point"
    assert got["final_call"] == "ambiguous", "depth alone is not a sub-kb duplication"
    assert not got["final_call"].startswith("dup")
    assert "no per-sample signal" in got["call_reason"]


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


# ---------------------------------------------------------------- junction FRACTION


def test_junction_alone_must_beat_the_clip_background():
    """THE dup_08 LEAK. `PfGCH1_dup_08` is a 2.2 kb whole-gene amplicon sharing this unit's LEFT
    breakpoint to within 4 bp, so its carriers pile up clipped reads at exactly our edge -- median
    58.5 per sample against 13.0 in gene-negatives. `SPT12078` reached a CONFIDENT call on 2
    matching reads out of 126 clipped (fraction 0.016) because `min_junction` is an absolute count.
    Every real carrier in that cohort sits at 0.21-0.61."""
    leak = microdup.classify(200.0, 2.678, 0.979, n_junc=2, n_clip=126)
    assert leak[0] == "ambiguous", "2 of 126 clipped reads is not a junction"
    assert "below 0.10" in leak[1]

    real = microdup.classify(200.0, 1.2, 1.2, n_junc=25, n_clip=46)   # 0.543, steps too weak
    assert real == ("likely_dup", "junction reads")


def test_a_low_junction_fraction_is_forgiven_when_BOTH_steps_agree():
    """`PF0231-C` is a genuine two-step carrier at fraction 0.054. The floor exists because a bare
    count is unscaled when the junction is the ONLY signal -- not because a low fraction is itself
    disqualifying."""
    assert microdup.classify(200.0, 2.4, 2.2, n_junc=4, n_clip=74) == (
        "likely_dup", "junction reads and both steps")


def test_the_demoted_sample_stays_out_of_the_neutral_null():
    """`ambiguous`, not `likely_neutral`: there IS structural evidence, so the sample must not be
    allowed to define the baseline that everyone else is scored against."""
    call, _ = microdup.classify(200.0, 1.1, 0.9, n_junc=2, n_clip=126)
    assert call != "likely_neutral"
    rows = [_row(f"n{i}", "likely_neutral", _jit(0.50, i)) for i in range(20)]
    rows.append(_row("demoted", call, 0.50))
    out = microdup_cohort.score_group(rows, min_neutrals=15, high_prev=0.90,
                                      z_call=4.0, min_junction=2)
    assert out[0]["n_neutral"] == 20, "an ambiguous sample must not seed the null"


def test_junction_fraction_ignores_samples_with_no_junction_at_all():
    """The floor must not change the majority path: no junction reads is still `likely_neutral`,
    and a zero clip count must not divide by zero."""
    assert microdup.classify(200.0, 1.0, 1.0, n_junc=0, n_clip=0)[0] == "likely_neutral"
    assert microdup.classify(200.0, 1.0, 1.0, n_junc=0, n_clip=40)[0] == "likely_neutral"


def test_unusable_flank_still_wins_over_every_other_signal():
    assert microdup.classify(2.0, 3.0, 3.0, n_junc=99, n_clip=100)[0] == "unusable"
