"""amplicon: elevation-fraction scoring + per-gene ranking of candidate amplicons."""

from pf_cnv.amplicon import score_sample


def _cands():
    # two CRT candidates on chr7: a full amplicon and a longer one that overruns into flat coverage
    return [
        {"target_gene": "CRT", "chrom": "c", "id": "full", "name": "full", "start": 1000, "end": 2000},
        {"target_gene": "CRT", "chrom": "c", "id": "overrun", "name": "overrun", "start": 1000, "end": 4000},
    ]


def test_full_amplicon_ranks_above_overrun():
    # bins (start,end,dcr): 1000-2000 all CN2 (dcr 2), 2000-4000 flat; control (elsewhere) ~1
    bins = [(p, p + 100, 2.0) for p in range(1000, 2000, 100)]
    bins += [(p, p + 100, 1.0) for p in range(2000, 4000, 100)]
    bins += [(p, p + 100, 1.0) for p in range(5000, 8000, 100)]  # control region
    dcr = {"c": bins}
    rows = score_sample(dcr, _cands(), elevation_ratio=1.5, control_pad=0)
    by_id = {r["id"]: r for r in rows}
    # the full amplicon is 100% elevated; the overrun is only ~1/3 elevated
    assert by_id["full"]["elevation_fraction"] == 1.0
    assert by_id["overrun"]["elevation_fraction"] < 0.6
    # ranking: full is rank 1
    assert by_id["full"]["rank"] == 1 and by_id["overrun"]["rank"] == 2


def test_longest_wins_when_both_fully_elevated():
    # a short amplicon contained in a longer one; BOTH fully elevated -> longer wins (captures extent)
    cands = [
        {"target_gene": "CRT", "chrom": "c", "id": "short", "name": "short", "start": 1000, "end": 2000},
        {"target_gene": "CRT", "chrom": "c", "id": "long", "name": "long", "start": 1000, "end": 3000},
    ]
    bins = [(p, p + 100, 2.0) for p in range(1000, 3000, 100)]      # 1000-3000 all elevated
    bins += [(p, p + 100, 1.0) for p in range(5000, 9000, 100)]     # control
    rows = score_sample({"c": bins}, cands, elevation_ratio=1.5, control_pad=0)
    by_id = {r["id"]: r for r in rows}
    assert by_id["short"]["elevation_fraction"] == by_id["long"]["elevation_fraction"] == 1.0
    assert by_id["long"]["rank"] == 1 and by_id["short"]["rank"] == 2  # longest wins the tie


def test_negative_sample_low_fraction():
    # flat coverage everywhere -> nothing elevated
    dcr = {"c": [(p, p + 100, 1.0) for p in range(1000, 8000, 100)]}
    rows = score_sample(dcr, _cands(), elevation_ratio=1.5, control_pad=0)
    assert all(r["elevation_fraction"] == 0.0 for r in rows)
