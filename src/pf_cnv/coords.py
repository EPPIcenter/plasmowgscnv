"""One place for the 1-based -> 0-based conversion of reported coordinates.

House rule: coordinates this pipeline reports are 0-based half-open, so a covscan window, a gCNV
bin, a het block and a Delly breakend can be intersected with a plain interval test.

The rule is about our reports, not about file formats. A format that defines its own convention
keeps it, so the tools that read it are not broken:

* ``.vcf`` stays 1-based (VCF spec);
* ``.bed`` stays 0-based half-open (BED spec);
* curated input assets stay in whatever their source uses, declared in the filename
  (``regions-2026_07.onebased.txt``), because converting while transcribing from GFF/publication
  coordinates is an easy way to introduce off-by-one errors.

Where a tool's own numbers are converted to keep the axis uniform (GATK's denoised copy ratios,
Delly's VCF), that is recorded in assets/results_README.md.

Points and intervals do not convert the same way: see ``interval0``.
"""

from __future__ import annotations


def pos0(pos1: int) -> int:
    """A 1-based point (a SNP, a breakend) -> 0-based. Clamped at 0."""
    return max(0, int(pos1) - 1)


def interval0(start1: int, end1: int) -> tuple[int, int]:
    """A 1-based inclusive interval -> 0-based half-open [start, end).

    Only the start moves: 1-based inclusive ``[s, e]`` covers the same bases as 0-based half-open
    ``[s-1, e)``, so ``end - start`` is the true length. Subtracting 1 from both would shorten every
    interval by one base.
    """
    return max(0, int(start1) - 1), int(end1)
