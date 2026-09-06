"""One place for the 1-based -> 0-based conversion every report goes through.

**House rule: every coordinate this pipeline REPORTS is 0-based half-open.** That is what makes the
outputs joinable without thinking -- a covscan window, a gCNV bin, a het block and a Delly breakend
all line up on the same axis, so intersecting them is a plain interval test.

The rule is about OUR reports, not about file formats. A format that defines its own convention
keeps it, so the tools that read it are not broken:

* ``.vcf`` stays 1-based (VCF spec);
* ``.bed`` stays 0-based half-open (BED spec) -- already what the house BED writers emit;
* curated INPUT assets stay in whatever their source uses, declared in the filename
  (``regions-20130225.onebased.txt``), because they are transcribed from GFF/publication
  coordinates and silently re-cutting them at transcription time is how off-by-ones get in.

Where we deliberately re-cut a tool's own numbers to keep the axis uniform (GATK's denoised copy
ratios, Delly's VCF), that is recorded in assets/results_README.md.

Two shapes, and they do NOT convert the same way -- see ``interval0`` for the trap.
"""

from __future__ import annotations


def pos0(pos1: int) -> int:
    """A 1-based POINT (a SNP, a breakend) -> 0-based. Clamped at 0."""
    return max(0, int(pos1) - 1)


def interval0(start1: int, end1: int) -> tuple[int, int]:
    """A 1-based INCLUSIVE interval -> 0-based half-open [start, end).

    Only the start moves: 1-based inclusive ``[s, e]`` covers the same bases as 0-based half-open
    ``[s-1, e)``, so the end passes through unchanged and ``end - start`` is the true length. The
    common mistake is subtracting 1 from BOTH, which silently shortens every interval by one base.
    """
    return max(0, int(start1) - 1), int(end1)
