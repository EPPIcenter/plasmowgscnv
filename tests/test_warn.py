"""WARNINGS: one place a reader looks to find inputs that could not be processed."""

from pf_cnv.warn import collect, read_status, render


def _w(p, name, source, rows):
    f = p / name
    f.write_text(f"sample\t{source}_status\tnote\n" + "".join(f"{s}\t{c}\t{n}\n" for s, c, n in rows))
    return str(f)


def test_source_is_taken_from_the_status_column_name(tmp_path):
    src, rows = read_status(_w(tmp_path, "g.tsv", "gcnv", [("S1", "ok", "")]))
    assert src == "gcnv" and rows[0]["sample"] == "S1"


def test_only_non_ok_rows_become_issues_but_all_rows_are_counted(tmp_path):
    f = _w(tmp_path, "g.tsv", "gcnv",
           [("S1", "ok", ""), ("S2", "unparseable_bam", "malformed"), ("S3", "ok", "")])
    issues, checked = collect([f])
    assert checked["gcnv"] == 3, "the denominator must be every sample checked"
    assert list(issues) == [("gcnv", "unparseable_bam")]
    assert issues[("gcnv", "unparseable_bam")] == [("S2", "malformed")]


def test_a_clean_run_says_so_rather_than_being_empty(tmp_path):
    """An empty file reads as 'nothing ran'; a clean run should read as 'nothing was wrong'."""
    out = render(*collect([_w(tmp_path, "g.tsv", "gcnv", [("S1", "ok", ""), ("S2", "ok", "")])]))
    assert "No issues detected" in out
    assert "2 sample-checks" in out


def test_sources_are_merged_into_one_report(tmp_path):
    a = _w(tmp_path, "g.tsv", "gcnv", [("S1", "unparseable_bam", "malformed BAM")])
    b = _w(tmp_path, "d.tsv", "delly", [("S2", "no_call_timeout", "too slow"), ("S3", "ok", "")])
    out = render(*collect([a, b]))
    assert "[gcnv] unparseable_bam" in out and "[delly] no_call_timeout" in out
    assert "S1" in out and "S2" in out
    assert "S3" not in out, "an ok sample must not be listed as an issue"


def test_a_long_issue_list_is_truncated_with_a_count(tmp_path):
    rows = [(f"S{i}", "no_call_timeout", "slow") for i in range(40)]
    out = render(*collect([_w(tmp_path, "d.tsv", "delly", rows)]))
    assert "40 sample(s)" in out and "and 15 more" in out


def test_no_status_tables_is_reported_as_unchecked_not_as_clean(tmp_path):
    """Distinguishing 'nothing was checked' from 'nothing was wrong' is the whole point."""
    out = render(*collect([]))
    assert "nothing could be checked" in out
    assert "No issues detected" not in out
