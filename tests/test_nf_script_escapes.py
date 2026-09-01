"""Guard against Groovy string-escape bugs in Nextflow script blocks.

These do NOT show up in `nextflow -preview`: preview compiles the DAG but never renders
`.command.sh`, so a broken escape inside a script block passes every static check and only surfaces
when a real task runs. One cost a full 24-sample pipeline run: an escaped backtick (\\`timeout\\`)
in DELLY_CALL shifted every subsequent ${...} substitution, so delly got `-g 1 -q <bam>` and
aborted on all 24 samples.
"""
from pathlib import Path

import pytest

NF = sorted(Path(__file__).resolve().parents[1].glob("**/*.nf"))


def test_there_are_nf_files_to_check():
    assert NF, "no .nf files found -- the guard below would pass vacuously"


@pytest.mark.parametrize("f", NF, ids=lambda p: str(p.name))
def test_no_backslash_backtick_in_nf(f):
    """Groovy mangles \\` inside a \"\"\"...\"\"\" script block and silently misaligns the
    ${...} interpolations that follow it. Quote shell words some other way."""
    for i, line in enumerate(f.read_text().splitlines(), 1):
        assert "\\`" not in line, (
            f"{f}:{i} has a backslash-backtick inside a Nextflow script string. "
            f"Groovy mangles it and shifts every later ${{...}} substitution. Line: {line.strip()}")
