"""genotype: MalariaGEN rule -- amplify a clean CN=2 event, uncallable on noise."""

from pf_cnv.genotype import Segment, genotype


def _dcr(chrom, segs):
    """Build 500 bp dCR bins matching each segment's CN (clean model fit)."""
    bins = []
    for s in segs:
        p = s.start
        while p < s.end:
            bins.append((chrom, p, p + 500, float(s.cn)))
            p += 500
    return bins


def test_clean_amplification_called():
    chrom = "Pf3D7_07_v3"
    segs = [
        Segment(chrom, 154770, 402000, 1, 3000, 50, 400),
        Segment(chrom, 402000, 407000, 2, 859, 4, 10),   # covers the gene, QS>=400
        Segment(chrom, 407000, 654769, 1, 3000, 50, 400),
    ]
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup")
    assert g.gt == 1 and g.reason == "called" and g.determining_cn == 2


def test_over_segmented_at_call_site_is_uncallable():
    chrom = "Pf3D7_07_v3"
    # 8 fragmented segments straddling the CRT call region (363968-442800) -> uncallable
    segs = [Segment(chrom, 360000 + i * 10000, 370000 + i * 10000, (2 if i % 2 else 1), 500, 50, 20)
            for i in range(8)]
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup",
                 call_region_start=363968, call_region_end=442800)
    assert g.gt == -1 and "segments" in g.reason


def test_noise_away_from_call_site_still_callable():
    # A clean CN=2 amplicon over the gene stays callable even when the contig is fragmented
    # far from the call site -- the guard is scoped to the call region, not the whole contig.
    chrom = "Pf3D7_07_v3"
    segs = [
        Segment(chrom, 154770, 402000, 1, 3000, 50, 400),
        Segment(chrom, 402000, 407000, 2, 859, 4, 10),      # amplicon over the gene
        Segment(chrom, 407000, 600000, 1, 3000, 50, 400),
    ] + [Segment(chrom, 600000 + i * 5000, 605000 + i * 5000, (2 if i % 2 else 1), 500, 50, 20)
         for i in range(8)]                                  # 8-segment mess far downstream
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup",
                 call_region_start=363968, call_region_end=442800)
    assert g.gt == 1 and g.reason == "called" and g.determining_cn == 2


def test_flat_normal_not_amplified():
    chrom = "Pf3D7_07_v3"
    segs = [Segment(chrom, 154770, 654769, 1, 3000, 50, 900)]  # all CN=1
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup")
    assert g.gt == 0


def test_high_cn1_fraction_required():
    # CN=1 occupies < 80% of the contig -> uncallable (too much CN!=1 == noise)
    chrom = "Pf3D7_07_v3"
    segs = [
        Segment(chrom, 0, 100000, 1, 3000, 50, 200),
        Segment(chrom, 100000, 400000, 2, 800, 50, 600),  # 75% CN=2
    ]
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup")
    assert g.gt == -1
