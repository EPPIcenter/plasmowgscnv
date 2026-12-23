"""Collect every per-sample status table into ONE human-readable WARNINGS file.

Each evidence line that can skip a sample writes a status TSV with a row for EVERY sample --
`sample`, `<source>_status`, `note` -- so "nothing was skipped" is a positive statement rather than
the absence of a file. Those tables are per-line and easy to miss, which is the problem this solves:
a reader should not have to know which lines can skip, or where each one puts its table, to find out
that an input was unusable.

Anything whose status is not `ok` is an issue. The file is written even when there are none, and
says so explicitly -- a clean run should look clean, not empty.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

OK = "ok"
MAX_LISTED = 25


def read_status(path: str | Path) -> tuple[str, list[dict]]:
    """One status TSV -> (source, rows). `source` comes from the `<source>_status` column name."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return "", []
    col = next((c for c in rows[0] if c.endswith("_status")), None)
    if col is None:
        return "", []
    source = col[: -len("_status")]
    out = [{"sample": r.get("sample", ""), "code": (r.get(col) or "").strip(),
            "note": (r.get("note") or "").strip()} for r in rows]
    return source, out


def collect(paths) -> tuple[dict, dict]:
    """-> (issues keyed (source, code) -> [(sample, note)], checked counts per source)."""
    issues: dict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)
    checked: dict[str, int] = defaultdict(int)
    for p in paths:
        source, rows = read_status(p)
        if not source:
            continue
        checked[source] += len(rows)
        for r in rows:
            if r["code"] and r["code"] != OK:
                issues[(source, r["code"])].append((r["sample"], r["note"]))
    return issues, checked


def render(issues: dict, checked: dict) -> str:
    n = sum(len(v) for v in issues.values())
    L = ["wgs_cnv_workflow -- WARNINGS",
         "=" * 60,
         "",
         "Every entry below is an input or a sample that needs a human decision. These are",
         "NOT call-quality flags (those live in calls.tsv `confidence` / `coverage_qc`); they",
         "are cases where a line could not run for a sample, or had to fall back.",
         ""]
    if not checked:
        L += ["No status tables were produced by this run, so nothing could be checked.", ""]
        return "\n".join(L)
    L += ["SUMMARY", "-------"]
    for source in sorted(checked):
        k = sum(len(v) for (s, _c), v in issues.items() if s == source)
        L.append(f"  {source:<10} {k:>5} issue(s)   ({checked[source]} sample-checks)")
    L += [""]
    if n == 0:
        L += ["No issues detected. Every sample was processed by every line that ran.", ""]
        return "\n".join(L)
    L += [f"ISSUES ({n} total)", "-" * 20, ""]
    for (source, code), entries in sorted(issues.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        L.append(f"[{source}] {code} -- {len(entries)} sample(s)")
        note = next((nt for _s, nt in entries if nt), "")
        if note:
            L.append(f"    {note}")
        for smp, _nt in entries[:MAX_LISTED]:
            L.append(f"      {smp}")
        if len(entries) > MAX_LISTED:
            L.append(f"      ... and {len(entries) - MAX_LISTED} more")
        L.append("")
    return "\n".join(L)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--status", nargs="*", default=[], help="per-line status TSVs")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)
    issues, checked = collect(args.status)
    Path(args.out).write_text(render(issues, checked) + "\n")
    n = sum(len(v) for v in issues.values())
    print(f"warn: {n} issue(s) across {len(checked)} line(s) -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
