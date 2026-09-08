"""WindowRatios must be a drop-in for the list of dicts it replaced -- same rows, same order."""

from statistics import median

from pf_cnv.naivecov import WindowRatios


def _fixture():
    """Two clusters, one window absent from one sample, one cluster with no data at a window."""
    wins = {("c1", 0, 10): ("G1", "c1", 0, 10), ("c1", 10, 20): ("G1", "c1", 10, 20)}
    norm = {
        "S1": {("c1", 0, 10): 1.0, ("c1", 10, 20): 2.0},
        "S2": {("c1", 0, 10): 3.0},                       # missing the second window
        "S3": {("c1", 10, 20): 4.0},
    }
    clusters = ["A", "B"]
    members = {"A": ["S1", "S2"], "B": ["S3"]}
    cmed = {}
    for key in wins:
        for c in clusters:
            vals = [norm[s][key] for s in members[c] if key in norm[s]]
            if vals:
                cmed[(key, c)] = median(vals)
    return norm, sorted(wins.items()), clusters, members, cmed


def _reference(norm, windows, clusters, members, cmed):
    """The ORIGINAL eager implementation, kept here as the oracle."""
    out = []
    for key, (gene, chrom, st, en) in windows:
        for c in clusters:
            vals = [norm[s][key] for s in members[c] if key in norm[s]]
            if not vals:
                continue
            cm = median(vals)
            for s in members[c]:
                if key not in norm[s]:
                    continue
                out.append(dict(sample=s, cohort=c, gene=gene, chrom=chrom, start=st, end=en,
                                sample_norm=norm[s][key],
                                ratio=norm[s][key] / cm if cm > 0 else float("nan")))
    return out


def test_lazy_rows_match_the_eager_implementation_exactly():
    args = _fixture()
    assert list(WindowRatios(*args)) == _reference(*args), "same rows, same order"


def test_it_is_RE_iterable_not_a_one_shot_generator():
    """The rows are consumed three times downstream; a bare generator would yield nothing on the
    second pass and look like an empty result rather than failing."""
    wr = WindowRatios(*_fixture())
    first, second = list(wr), list(wr)
    assert first and first == second


def test_len_counts_the_same_rows_it_yields():
    wr = WindowRatios(*_fixture())
    assert len(wr) == len(list(wr))


def test_a_sample_missing_a_window_is_skipped_not_emitted_as_nan():
    wr = WindowRatios(*_fixture())
    got = {(r["sample"], r["start"]) for r in wr}
    assert ("S2", 10) not in got, "S2 has no second window"
    assert ("S1", 10) in got and ("S3", 10) in got
