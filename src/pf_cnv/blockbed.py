"""One schema for every `blocks/*.bed` track, defined once.

Every line in every block BED carries the same first seven name tokens, in the same order, so a
consumer can split on `|` without knowing which file it is looking at:

    sample | locus | type | overlaps_gene=BOOL | len=BP | extra1 | extra2

- `locus`          the target gene the block sits in, or `outside_target`
- `type`           dup | del | het_block
- `overlaps_gene`  does the block touch the gene body at all? This is bare overlap, not "spans":
                   a het block starting halfway through a gene is still informative. Calling uses
                   its own, stricter tests.
- `len`            end - start, bp

There are always exactly two extras, always `key=value`. A caller may append further `key=value`
tokens after them (hetblock adds `near_gene`, naivecov adds `covers_gene`).
"""
from __future__ import annotations

OUTSIDE = "outside_target"


def overlaps(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    """Half-open overlap: [a_start, a_end) vs [b_start, b_end)."""
    return a_end > b_start and a_start < b_end


def loci_for(chrom: str, start: int, end: int, regions) -> list[tuple[str, int, int]]:
    """Every call region whose window the block falls in -> [(gene, gene_start, gene_end)].

    Empty when the block is outside every call window; the caller then emits one row with
    `locus=outside_target`. A block near adjacent genes (plasmepsin2/plasmepsin3) matches both and
    gets one row for each.
    """
    return [(g, gs, ge) for g, c, a, b, gs, ge in regions
            if c == chrom and overlaps(start, end, a, b)]


def name(sample: str, locus: str, btype: str, block_start: int, block_end: int,
         gene_start: int | None, gene_end: int | None,
         extra1: str, extra2: str) -> str:
    """Build the BED name. Unknown gene coordinates give overlaps_gene=NA, not FALSE: not knowing
    where the gene is differs from the block missing it."""
    if gene_start is None or gene_end is None:
        og = "NA"
    else:
        og = "TRUE" if overlaps(block_start, block_end, gene_start, gene_end) else "FALSE"
    return "|".join([
        sample,
        locus,
        btype,
        f"overlaps_gene={og}",
        f"len={block_end - block_start}",
        extra1,
        extra2,
    ])


def rows(sample: str, chrom: str, start: int, end: int, btype: str,
         regions, extra1: str, extra2: str, score, strand: str = "+"):
    """BED6 rows for one block: one per matching locus, or a single `outside_target` row.

    Yields tuples ready to join with tabs. `score` is passed through untouched: each line of evidence
    defines what its score means (QS, nsites, supporting reads).
    """
    hits = loci_for(chrom, start, end, regions)
    if not hits:
        # an outside_target block misses every gene, so overlaps_gene is FALSE; NA is reserved for
        # unknown gene coordinates
        nm = name(sample, OUTSIDE, btype, start, end, start, start, extra1, extra2)
        yield (chrom, start, end, nm, score, strand)
        return
    for gene, gs, ge in hits:
        yield (chrom, start, end,
               name(sample, gene, btype, start, end, gs, ge, extra1, extra2),
               score, strand)
