"""Guard against Groovy string-escape bugs in Nextflow script blocks.

These do NOT show up in `nextflow -preview`: preview compiles the DAG but never renders
`.command.sh`, so a broken escape inside a script block passes every static check and only surfaces
when a real task runs. One cost a full 24-sample pipeline run: an escaped backtick (\\`timeout\\`)
in DELLY_CALL shifted every subsequent ${...} substitution, so delly got `-g 1 -q <bam>` and
aborted on all 24 samples.
"""
import re
import subprocess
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


def _render(body: str) -> str:
    """Approximate what Groovy hands the shell for a \"\"\"...\"\"\" script block.

    Resolves the backslash escapes Groovy interprets, then collapses every ${...} to a bare
    word -- the interpolated VALUE cannot be known statically, but its quoting context can.
    """
    out, i = [], 0
    escapes = {"\\": "\\", "$": "$", '"': '"', "'": "'", "n": "\n", "t": "\t"}
    while i < len(body):
        c = body[i]
        if c == "\\" and i + 1 < len(body):
            out.append(escapes.get(body[i + 1], "\\" + body[i + 1]))
            i += 2
            continue
        out.append(c)
        i += 1
    rendered, s, i = [], "".join(out), 0
    while i < len(s):
        if s[i] == "$" and i + 1 < len(s) and s[i + 1] == "{":
            depth, j = 0, i + 1
            while j < len(s):
                if s[j] == "{":
                    depth += 1
                elif s[j] == "}":
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            rendered.append("VAL")
            i = j + 1
            continue
        rendered.append(s[i])
        i += 1
    return "".join(rendered)


@pytest.mark.parametrize("f", NF, ids=lambda p: str(p.name))
def test_script_blocks_are_valid_bash(f):
    """Render each script block and run `bash -n` over it.

    Catches unbalanced shell quoting -- most easily an apostrophe in a `#` comment INSIDE a
    single-quoted awk program, which closes the program early. GENOTYPE shipped exactly that
    ("Pf8's published methods"): awk got a truncated program plus four stray filename args and
    died with `missing } near end of file` on every sample.
    """
    src = f.read_text()
    for m in re.finditer(r'"""(.*?)"""', src, re.S):
        body = _render(m.group(1))
        if not body.strip():
            continue
        line = src[: m.start()].count("\n") + 1
        p = subprocess.run(["bash", "-n"], input=body, capture_output=True, text=True)
        assert p.returncode == 0, (
            f"{f}:{line} script block is not valid bash once rendered:\n{p.stderr.strip()}")
