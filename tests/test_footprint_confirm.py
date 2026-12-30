"""footprint_confirm: a duplication is a contiguous elevation that is unusual for the cohort."""

import gzip

import pytest

from pf_cnv.footprint_confirm import load_windows, main, sample_name, verdict_for


def _v(cr, pct, plateau):
    return verdict_for(cr, pct, plateau, min_pct=99.0, min_cr=1.5, min_plateau=2)


def test_a_contiguous_cohort_outlier_is_supported():
    assert _v(2.0, 99.5, 3) == "supported"


def test_a_single_window_spike_is_not_a_duplication():
    """Strong elevation in one window is noise; a duplication raises a contiguous run."""
    assert _v(5.4, 99.9, 1) == "spike_not_plateau"


def test_elevation_the_whole_cohort_shares_is_a_locus_effect():
    """A locus that is high in many samples is not a sample event, however high its ratio."""
    assert _v(6.2, 88.0, 4) == "locus_effect"


def test_flat_coverage_is_not_elevated():
    assert _v(1.05, 99.9, 0) == "not_elevated"


def test_sample_name_strips_the_mosdepth_suffix():
    assert sample_name("/x/y/S1.regions.bed.gz") == "S1"


def _bed(path, rows):
    with gzip.open(path, "wt") as fh:
        for c, s, e, d in rows:
            fh.write(f"{c}\t{s}\t{e}\tCore\t{d}\n")


def test_load_windows_normalises_on_the_WHOLE_genome(tmp_path):
    """The normaliser is the genome-wide median: a local baseline cannot separate 'duplicated in this
    sample' from 'high in every sample'."""
    f = tmp_path / "S.regions.bed.gz"
    _bed(f, [("c1", i * 500, (i + 1) * 500, 10.0) for i in range(20)]
         + [("c1", 10000 + i * 500, 10500 + i * 500, 40.0) for i in range(4)])
    med, keep = load_windows(str(f), {"c1": [(10100, 12000)]}, flank=0)
    assert med == 10.0                                  # genome median, not the local one
    assert sorted(keep.values()) == [40.0, 40.0, 40.0, 40.0]


def test_end_to_end_marks_a_real_plateau_and_a_spike(tmp_path):
    cov = tmp_path / "cov"
    cov.mkdir()
    # background samples: flat everywhere
    for i in range(8):
        _bed(cov / f"BG{i}.regions.bed.gz",
             [("c1", j * 500, (j + 1) * 500, 10.0) for j in range(40)])
    # CARRIER: a contiguous 2x plateau over the junction windows
    _bed(cov / "CARRIER.regions.bed.gz",
         [("c1", j * 500, (j + 1) * 500, 20.0 if 10 <= j <= 14 else 10.0) for j in range(40)])
    # SPIKE: one hot window over a junction narrow enough that the median cannot suppress it, so it
    # clears --min-cr but not --min-plateau
    _bed(cov / "SPIKE.regions.bed.gz",
         [("c1", j * 500, (j + 1) * 500, 60.0 if j == 11 else 10.0) for j in range(40)])
    j = tmp_path / "j.tsv"
    j.write_text("sample\tchrom\tleft_start\tright_end\tnovelty\tdiscovery_call\n"
                 "CARRIER\tc1\t5000\t7500\tnovel\t1\n"
                 "SPIKE\tc1\t5500\t5600\tnovel\t1\n")
    out = tmp_path / "o.tsv"
    main(["--junctions", str(j), "--regions", *[str(p) for p in sorted(cov.glob("*.gz"))],
          "--out", str(out)])
    got = {r.split("\t")[0]: r.split("\t")[7] for r in out.read_text().strip().split("\n")[1:]}
    assert got["CARRIER"] == "supported"
    assert got["SPIKE"] == "spike_not_plateau"


def test_no_candidates_still_writes_a_header(tmp_path):
    j = tmp_path / "j.tsv"
    j.write_text("sample\tchrom\tleft_start\tright_end\tnovelty\tdiscovery_call\n"
                 "S\tc1\t1\t2\tknown\t0\n")
    out = tmp_path / "o.tsv"
    assert main(["--junctions", str(j), "--regions", str(j), "--out", str(out)]) == 0
    assert out.read_text().startswith("sample\t")


def test_the_median_alone_suppresses_an_isolated_spike(tmp_path):
    """One hot window among six leaves the median, and so cr_in, at 1.0."""
    cov = tmp_path / "cov"
    cov.mkdir()
    for i in range(6):
        _bed(cov / f"BG{i}.regions.bed.gz",
             [("c1", j * 500, (j + 1) * 500, 10.0) for j in range(40)])
    _bed(cov / "SPIKE.regions.bed.gz",
         [("c1", j * 500, (j + 1) * 500, 60.0 if j == 11 else 10.0) for j in range(40)])
    j = tmp_path / "j.tsv"
    j.write_text("sample\tchrom\tleft_start\tright_end\tnovelty\tdiscovery_call\n"
                 "SPIKE\tc1\t5000\t7500\tnovel\t1\n")
    out = tmp_path / "o.tsv"
    main(["--junctions", str(j), "--regions", *[str(p) for p in sorted(cov.glob("*.gz"))],
          "--out", str(out)])
    row = out.read_text().strip().split("\n")[1].split("\t")
    assert float(row[4]) == pytest.approx(1.0)      # cr_in
    assert row[7] == "not_elevated"
