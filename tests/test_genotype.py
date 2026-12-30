"""genotype: the rule-based caller -- amplify a clean CN=2 event, uncallable on noise."""

from pf_cnv.genotype import Segment, classify_coverage_qc, genotype
from pf_cnv.genotype import main as genotype_main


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
    # 10 low-QS fragmented segments straddling the CRT call region (> max_segments=8) -> uncallable
    segs = [Segment(chrom, 355000 + i * 9000, 364000 + i * 9000, (2 if i % 2 else 1), 50, 20, 20)
            for i in range(10)]
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup",
                 call_region_start=363968, call_region_end=442800)
    assert g.gt == -1 and "segments" in g.reason


def test_confident_dup_rescued_despite_fragmentation():
    # >max_segments over the call site, but a confident CN=2 dup covers the gene (QS>=400) in a
    # well-calibrated sample -> guard bypassed, called.
    chrom = "Pf3D7_07_v3"
    segs = [
        Segment(chrom, 154770, 398000, 1, 3000, 50, 400),
        Segment(chrom, 398000, 408000, 2, 900, 50, 20),          # confident amplicon over the gene
    ] + [Segment(chrom, 408000 + i * 4000, 412000 + i * 4000, (2 if i % 2 else 1), 40, 20, 8)
         for i in range(10)]                                      # fragmentation within the call region
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup",
                 call_region_start=363968, call_region_end=442800, sample_median_dcr=1.02)
    assert g.gt == 1 and g.determining_cn == 2


def test_hyperamplified_not_rescued():
    # Same shape, but the sample is hyperamplified (median dCR >= qc_hyperamp) -> not rescued.
    chrom = "Pf3D7_07_v3"
    segs = [
        Segment(chrom, 154770, 398000, 1, 3000, 50, 400),
        Segment(chrom, 398000, 408000, 2, 900, 50, 20),
    ] + [Segment(chrom, 408000 + i * 4000, 412000 + i * 4000, (2 if i % 2 else 1), 40, 20, 8)
         for i in range(10)]
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup",
                 call_region_start=363968, call_region_end=442800, sample_median_dcr=1.6)
    assert g.gt == -1 and "segments" in g.reason


def test_coverage_qc_classification():
    assert classify_coverage_qc(1.00, 1.15, 1.3) == "pass"
    assert classify_coverage_qc(1.20, 1.15, 1.3) == "marginal"
    assert classify_coverage_qc(1.85, 1.15, 1.3) == "hyperamplified"
    assert classify_coverage_qc(None, 1.15, 1.3) == "unknown"
    # low tail, default bar 0.7
    assert classify_coverage_qc(0.067, 1.15, 1.3) == "hypoamplified"
    assert classify_coverage_qc(0.681, 1.15, 1.3) == "hypoamplified"
    assert classify_coverage_qc(0.721, 1.15, 1.3) == "pass"
    assert classify_coverage_qc(0.933, 1.15, 1.3) == "pass"
    assert classify_coverage_qc(0.60, 1.15, 1.3, 0.5) == "pass"        # threshold honoured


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


# --------------------------------------------------------------------------- #
# an amplicon-only call must still publish a coverage interval
# --------------------------------------------------------------------------- #
CHROM = "Pf3D7_07_v3"
AMP_START, AMP_END = 398869, 441600


def _write_amplicon_inputs(tmp_path, elevated: bool):
    """A dCR track that is flat CN=1 everywhere except (optionally) the CRT amplicon span, and the
    curated-candidate + call-region files genotype.main() needs. No gCNV segment covers the gene, so
    any gt==1 here can only have come from the amplicon detector."""
    seg = tmp_path / "segs.tsv"
    seg.write_text("chrom\tstart\tend\tcn\tqs\tqa\tnp\n"
                   f"{CHROM}\t154770\t654769\t1\t3000\t50\t400\n")
    dcr = tmp_path / "dcr.tsv"
    with open(dcr, "w") as fo:
        fo.write("chrom\tstart\tend\tratio\n")
        p = 154770
        while p < 654769:
            inside = AMP_START <= p and p + 500 <= AMP_END
            fo.write(f"{CHROM}\t{p}\t{p + 500}\t{2.0 if (inside and elevated) else 1.0}\n")
            p += 500
    cr = tmp_path / "call_regions.onebased.tsv"
    cr.write_text("gene\tgene_id\tchrom\tgene_start\tgene_end\tstrand\tcall_start\tcall_end\tprovenance\n"
                  f"CRT\tPF3D7_0709000\t{CHROM}\t403222\t406317\t+\t363968\t442800\ttest\n")
    bp = tmp_path / "tandem.tsv"
    bp.write_text("chrom\tfirst_breakpoint_start\tfirst_breakpoint_end\tsecond_breakpoint_start\t"
                  "second_breakpoint_end\tstart_gene_id\tend_gene_id\tbreakpoint_name\t"
                  "breakpoint_id\ttarget_gene\tuse\tnote\n"
                  f"{CHROM}\t{AMP_START}\t{AMP_START + 30}\t{AMP_END - 30}\t{AMP_END}\t"
                  "SCO1\tPF3D7_0709900\tCRT amplicon\tCRT_dup_1\tCRT\t1\t\n")
    return seg, dcr, cr, bp


def _run_genotype(tmp_path, elevated):
    seg, dcr, cr, bp = _write_amplicon_inputs(tmp_path, elevated)
    out = tmp_path / "S.gt.tsv"
    genotype_main(["--sample", "S", "--segments", str(seg), "--dcr", str(dcr),
                   "--call-regions", str(cr), "--breakpoints-tandem", str(bp), "--out", str(out)])
    hdr, row = out.read_text().rstrip("\n").split("\n")
    return dict(zip(hdr.split("\t"), row.split("\t")))


def test_amplicon_only_call_carries_the_amplicon_span(tmp_path):
    # integrate needs cov_start/cov_end to co-locate the het divergence block, so an amplicon-only
    # call must supply them too
    r = _run_genotype(tmp_path, elevated=True)
    assert r["gt"] == "1" and r["call_source"] == "amplicon"
    assert r["cov_start"] == str(AMP_START) and r["cov_end"] == str(AMP_END)


def test_no_amplicon_call_leaves_coverage_interval_blank(tmp_path):
    # flat coverage -> no amplicon call -> no interval invented
    r = _run_genotype(tmp_path, elevated=False)
    assert r["gt"] != "1"
    assert r["cov_start"] == "" and r["cov_end"] == ""


def test_high_qa_does_not_rescue_a_low_qs_duplication():
    """QA is informational, as in GATK: only QS admits a duplication. This segment has a high QA and a
    QS below the bar, so it must not be called.
    """
    chrom = "Pf3D7_07_v3"
    segs = [
        # flanking QS is below the 1000 rescue bar on purpose: above it, the rescue path would admit
        # the call regardless of the dup segment's QS
        Segment(chrom, 154770, 402000, 1, 500, 50, 400),
        Segment(chrom, 402000, 407000, 2, 120, 99, 10),   # QS 120 < 400, high QA
        Segment(chrom, 407000, 654769, 1, 500, 50, 400),
    ]
    g = genotype(segs, _dcr(chrom, segs), chrom, 403222, 406317, "dup")
    assert g.gt != 1, "a high QA must not admit a duplication below the QS bar"


def test_dup_and_del_bars_move_independently():
    """qs_dup and qs_del are separate knobs, because GATK filters the two directions differently (dup
    50, hom del 400)."""
    chrom = "Pf3D7_07_v3"
    segs = [
        Segment(chrom, 154770, 402000, 1, 500, 50, 400),   # below the 1000 rescue bar
        Segment(chrom, 402000, 407000, 2, 120, 4, 10),    # QS 120
        Segment(chrom, 407000, 654769, 1, 500, 50, 400),
    ]
    dcr = _dcr(chrom, segs)
    assert genotype(segs, dcr, chrom, 403222, 406317, "dup").gt != 1        # default 400
    assert genotype(segs, dcr, chrom, 403222, 406317, "dup", qs_dup=100).gt == 1
    # loosening the deletion bar must not touch the duplication decision
    assert genotype(segs, dcr, chrom, 403222, 406317, "dup", qs_del=1).gt != 1
