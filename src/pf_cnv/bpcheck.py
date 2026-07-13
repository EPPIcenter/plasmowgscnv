"""Validate the curated breakpoint TSVs.

Catches the class of bug that produced ``PfMDR1_dup_5`` in the MalariaGEN assets, where
``second_breakpoint_start=965409`` / ``second_breakpoint_end=865428`` -- a digit
transposition (``865428 < 965409``) that silently pointed the faceaway search window at the
wrong locus. Run this in CI and before every faceaway run.

Checks per row:
  * every ``*_start`` <= its paired ``*_end`` (catches the transposition class);
  * breakpoints are in ascending order along the contig (first < second < ... );
  * ``use`` is 0 or 1;
  * ``chrom`` and ``breakpoint_id`` are non-empty;
  * ``breakpoint_id`` is unique within the file.

Exit code 0 = clean, 1 = problems found. Nothing is mutated.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .breakpoints import BreakpointRow, read_dtd, read_tandem

# (start_col, end_col) pairs that must satisfy start <= end
_TANDEM_PAIRS = [
    ("first_breakpoint_start", "first_breakpoint_end"),
    ("second_breakpoint_start", "second_breakpoint_end"),
]
_DTD_PAIRS = [
    ("first_breakpoint_start", "first_breakpoint_end"),
    ("second_breakpoint_start", "second_breakpoint_end"),
    ("third_breakpoint_start", "third_breakpoint_end"),
    ("fourth_breakpoint_start", "fourth_breakpoint_end"),
]
# columns whose values must be strictly increasing across a row (breakpoint ordering)
_TANDEM_ORDER = ["first_breakpoint_start", "second_breakpoint_start"]
_DTD_ORDER = [
    "first_breakpoint_start",
    "second_breakpoint_start",
    "third_breakpoint_start",
    "fourth_breakpoint_start",
]


def _check_rows(
    rows: list[BreakpointRow], pairs, order_cols, label: str
) -> list[str]:
    problems: list[str] = []
    seen_ids: dict[str, int] = {}
    for i, row in enumerate(rows, start=1):
        bid = str(row.get("breakpoint_id", "")).strip()
        chrom = str(row.get("chrom", "")).strip()
        tag = f"{label} row {i} ({bid or '<no id>'})"

        if not chrom:
            problems.append(f"{tag}: empty chrom")
        if not bid:
            problems.append(f"{tag}: empty breakpoint_id")
        elif bid in seen_ids:
            problems.append(
                f"{tag}: duplicate breakpoint_id (also row {seen_ids[bid]})"
            )
        else:
            seen_ids[bid] = i

        use = str(row.get("use", "")).strip()
        if use not in ("0", "1"):
            problems.append(f"{tag}: use must be 0 or 1, got {use!r}")

        for start_col, end_col in pairs:
            s, e = row.get(start_col), row.get(end_col)
            if isinstance(s, int) and isinstance(e, int) and e < s:
                problems.append(
                    f"{tag}: {end_col} ({e}) < {start_col} ({s}) "
                    f"-- transposition/typo?"
                )

        present = [row.get(c) for c in order_cols]
        ints = [v for v in present if isinstance(v, int)]
        if len(ints) == len(present):
            for a, b, ca, cb in zip(ints, ints[1:], order_cols, order_cols[1:]):
                if not a < b:
                    problems.append(
                        f"{tag}: breakpoints not ascending: {ca} ({a}) >= {cb} ({b})"
                    )
    return problems


def check(tandem_fn: str | Path | None, dtd_fn: str | Path | None) -> list[str]:
    """Return a list of problem strings (empty == valid)."""
    problems: list[str] = []
    if tandem_fn is not None:
        problems += _check_rows(
            read_tandem(tandem_fn), _TANDEM_PAIRS, _TANDEM_ORDER, "tandem"
        )
    if dtd_fn is not None:
        problems += _check_rows(read_dtd(dtd_fn), _DTD_PAIRS, _DTD_ORDER, "dtd")
    return problems


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--tandem", help="tandem-duplication breakpoints TSV")
    p.add_argument("--dtd", help="dup-trpinv-dup (DTD) breakpoints TSV")
    args = p.parse_args(argv)

    if not args.tandem and not args.dtd:
        p.error("provide at least one of --tandem / --dtd")

    problems = check(args.tandem, args.dtd)
    if problems:
        print(f"bpcheck: {len(problems)} problem(s) found:", file=sys.stderr)
        for msg in problems:
            print(f"  - {msg}", file=sys.stderr)
        return 1
    print("bpcheck: all breakpoint records valid", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
