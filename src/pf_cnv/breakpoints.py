"""Shared readers for the curated breakpoint TSVs.

Two flavours:

* tandem  (assets/breakpoints_tandem.onebased.tsv) -- everted-pair (faceaway) duplications. Columns:
    chrom, first_breakpoint_start, first_breakpoint_end,
    second_breakpoint_start, second_breakpoint_end,
    start_gene_id, end_gene_id, breakpoint_name, breakpoint_id, target_gene, use, note

* dtd     (assets/breakpoints_dtd.onebased.tsv) -- dup-triplication-inverted-dup (same-direction).
    Four breakpoints (first..fourth), an inverted middle segment; columns:
    chrom, first_breakpoint_{start,end}, second_..., third_..., fourth_...,
    first_gene_id..fourth_gene_id, breakpoint_name, breakpoint_id, target_gene, use, note

The reference implementation (MalariaGEN create_breakpoint_read_counts_file) indexed these
by positional .iloc[] which silently breaks if a column is inserted. Here everything is
addressed by name.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path

TANDEM_COLUMNS = [
    "chrom",
    "first_breakpoint_start",
    "first_breakpoint_end",
    "second_breakpoint_start",
    "second_breakpoint_end",
    "start_gene_id",
    "end_gene_id",
    "breakpoint_name",
    "breakpoint_id",
    "target_gene",
    "use",
    "note",
]

DTD_COLUMNS = [
    "chrom",
    "first_breakpoint_start",
    "first_breakpoint_end",
    "second_breakpoint_start",
    "second_breakpoint_end",
    "third_breakpoint_start",
    "third_breakpoint_end",
    "fourth_breakpoint_start",
    "fourth_breakpoint_end",
    "first_gene_id",
    "second_gene_id",
    "third_gene_id",
    "fourth_gene_id",
    "breakpoint_name",
    "breakpoint_id",
    "target_gene",
    "use",
    "note",
]

_INT_COLUMNS = {c for c in TANDEM_COLUMNS + DTD_COLUMNS if c.endswith(("_start", "_end"))}


@dataclass
class BreakpointRow:
    """One breakpoint record, addressed by column name."""

    values: dict = field(default_factory=dict)

    def __getitem__(self, key: str):
        return self.values[key]

    def get(self, key: str, default=None):
        return self.values.get(key, default)

    @property
    def use(self) -> bool:
        return str(self.values.get("use", "1")).strip() == "1"


def _read(path: str | Path, required_columns: list[str]) -> list[BreakpointRow]:
    path = Path(path)
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = reader.fieldnames or []
        missing = [c for c in required_columns if c not in header]
        if missing:
            raise ValueError(
                f"{path}: missing required column(s): {', '.join(missing)}\n"
                f"  found: {', '.join(header)}"
            )
        rows: list[BreakpointRow] = []
        for lineno, raw in enumerate(reader, start=2):
            values = dict(raw)
            for col in _INT_COLUMNS:
                if values.get(col, "") not in ("", None):
                    try:
                        values[col] = int(values[col])
                    except (TypeError, ValueError) as exc:
                        raise ValueError(
                            f"{path}:{lineno}: column {col!r} is not an integer: "
                            f"{values[col]!r}"
                        ) from exc
            rows.append(BreakpointRow(values))
        return rows


def read_tandem(path: str | Path) -> list[BreakpointRow]:
    return _read(path, TANDEM_COLUMNS)


def read_dtd(path: str | Path) -> list[BreakpointRow]:
    return _read(path, DTD_COLUMNS)
