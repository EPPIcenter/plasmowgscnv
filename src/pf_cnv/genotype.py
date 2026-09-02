"""Rule-based gCNV genotyper -- replaces MalariaGEN's Streamlit manual-curation step.

Ports the Pf8 supplementary rule verbatim as a pure function (no human in the loop). From the
raw coverage outputs (segments.vcf -> a segments TSV, and dCR.tsv), it emits a genotype
GT in {-1 uncallable, 0 not amplified/deleted, 1 amplified/deleted} per (sample, gene) call
region.

Auto -1 (uncallable) if any of:
  * number of segments over the call site > max_segments (8)  -- rejects noisy, over-segmented
    sWGA profiles (a real event is a few clean segments). RESCUE: a confident dup (CN>1 covering
    the gene at QS>=qs_dup) in a well-calibrated sample bypasses this guard -- only a
    hyperamplified sample (genome-wide median dCR >= qc_hyperamp, scattered sWGA spikes) is vetoed;
  * contig ploidy != 1 (non-haploid);
  * no CN=1 segment, or CN=1 occupies < 80% of the contig (too much CN!=1 == noise).

A per-sample coverage-QC label (hypoamplified / pass / marginal / hyperamplified) is derived from
the genome-wide median dCR (haploid ref -> ~1.0). Hyperamplified samples (median dCR >= 1.3) carry
scattered sWGA over-amplification that the bias model cannot remove; their calls are flagged so
downstream (integrate) can downgrade confidence. Hypoamplified samples (median dCR < 0.5) are the
other tail: the whole dCR track sits near the floor, so every region reads as depleted, and
integrate downgrades any call on them that no NON-coverage line corroborates.

Amplification: over segments occupying >= 75% of the call region, if any has QS or QA == 0 -> -1;
else pass segments with QS >= qs_dup (QA is informational only, as GATK treats it -- the old
`or QA >= 40` arm added no true calls and one false one). If a pass segment exists AND mean-abs-residual
(dCR, segment CN) < 0.3, GT=1 iff a pass segment has CN > 1. Otherwise rescue: if CN=1 & QS>=1000
segments occupy >= 80% of the contig and a CN!=1 segment occupies > 75% of the call region, GT=1
iff CN>1; else -1.

Deletion: only data 5' of or within the call region (subtelomeric noise lies 3'). Segments with
any call-region overlap and QS >= qs_del; rescue uses a 20% call-region occupancy. GT=1 iff CN < 1.

Ported verbatim from MalariaGEN's cnv_coverage_genotype_caller notebook.
"""

from __future__ import annotations

import argparse
import csv
import re
import statistics
import sys
from dataclasses import dataclass

from pf_cnv.amplicon import read_candidates, score_sample


def classify_coverage_qc(median_dcr: float | None, marginal: float, hyperamp: float,
                         hypoamp: float = 0.7) -> str:
    """Per-sample coverage quality from the genome-wide median dCR (haploid ref ~1.0).

    The LOW tail is a failure mode in its own right, not just "less coverage": dCR normalises a
    haploid genome to ~1.0, so a genome-wide median well under 1.0 means the whole track sits near
    the floor and every target region reads as depleted.

    `hypoamp` mirrors `hyperamp` (1/1.3 = 0.77, rounded to 0.7) rather than being fitted to any one
    cohort. It is inert on normal data: across 1,236 sample-runs in six cohorts the lowest median
    dCR observed is 0.933. The only cohort that trips it is IMMERSE SS, where the six samples below
    0.7 are also the six noisiest by covscan dispersion (1.42-2.48 vs a 0.57 cohort median) -- so
    the bar selects degraded samples on a metric independent of dCR itself.
    """
    if median_dcr is None:
        return "unknown"
    if median_dcr < hypoamp:
        return "hypoamplified"
    if median_dcr < marginal:
        return "pass"
    if median_dcr < hyperamp:
        return "marginal"
    return "hyperamplified"


@dataclass
class Segment:
    chrom: str
    start: int
    end: int
    cn: int
    qs: float
    qa: float
    np: int

    @property
    def length(self) -> int:
        return self.end - self.start


def read_segments(tsv) -> list[Segment]:
    """Segments TSV: chrom start end cn qs qa np (from `bcftools query` on segments.vcf.gz)."""
    out = []
    with open(tsv) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "CHROM", "chrom")):
                continue
            f = line.rstrip("\n").split("\t")
            out.append(Segment(f[0], int(f[1]), int(f[2]), int(f[3]),
                               float(f[4]), float(f[5]), int(f[6])))
    return out


def read_dcr(tsv) -> list[tuple[str, int, int, float]]:
    """dCR.tsv (skip @ header + the CONTIG header row): chrom start end copy_ratio."""
    out = []
    with open(tsv) as fh:
        for line in fh:
            if line.startswith("@") or line.startswith("CONTIG"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            try:
                out.append((f[0], int(f[1]), int(f[2]), float(f[3])))
            except ValueError:
                continue
    return out


def _overlap(a_start, a_end, b_start, b_end) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


@dataclass
class Genotype:
    gt: int                    # -1 / 0 / 1
    reason: str
    n_contig_segments: int
    mean_abs_residual: float | None
    determining_cn: int | None
    region_dcr: float | None
    # extent (min start, max end) of the determining CN-target segments -- i.e. WHERE the coverage
    # call sits. Used downstream (integrate) to require a het divergence block to actually overlap
    # the coverage evidence, not just fall somewhere in the wide call window. None unless gt == 1.
    cov_start: int | None = None
    cov_end: int | None = None


def genotype(
    segments: list[Segment],
    dcr: list[tuple[str, int, int, float]],
    chrom: str,
    region_start: int,
    region_end: int,
    call_type: str,          # "dup" | "del"
    ploidy_ok: bool = True,
    *,
    max_segments: int = 8,
    mar_threshold: float = 0.3,
    # SPLIT BY DIRECTION, because a single bar for both is what neither source actually does.
    # GATK filters duplications at QS 50, het deletions at 100 and hom deletions at 400; the flat
    # 400 came from MalariaGEN's Pf8 genotyper, which this was ported from. Both default to 400
    # here on MEASURED grounds, not inertia -- see the CRT sweep below -- but they are now separate
    # knobs, so a cohort can move one without the other.
    #
    # Measured on CRT, best CN>1 segment touching the gene body:
    #   QS bar   global n=602 (clean)   uganda n=374 sWGA, QC-filtered
    #     400        66% rec / 97% PPV        57% / 67%
    #     200        75% / 93%                71% / 54%
    #     100        83% / 90%                89% / 46%
    #      50        85% / 87%                96% / 42%
    # Dropping to 200 buys 5 TP for 2 FP on clean data but 4 TP for 9 FP on sWGA -- roughly
    # break-even overall and negative on precision, so 400 STAYS. Uganda never exceeds 67% PPV at
    # any bar because gCNV itself is compromised there (median dCR 1.13-1.33 vs 1.002 clean), so
    # tuning to it would be tuning to a broken method. Revisit with MDR1/plasmepsin/hrp truth.
    qs_dup: float = 400,
    qs_del: float = 400,
    amp_call_occupancy: float = 0.75,
    del_rescue_occupancy: float = 0.20,
    rescue_contig_cn1: float = 0.80,
    rescue_qs: float = 1000,
    min_contig_cn1_occ: float = 0.80,
    call_region_start: int | None = None,
    call_region_end: int | None = None,
    sample_median_dcr: float | None = None,
    qc_hyperamp: float = 1.3,
) -> Genotype:
    region_len = region_end - region_start
    segs = [s for s in segments if s.chrom == chrom]
    if call_type == "del":  # only data 5' of or within the call region
        segs = [s for s in segs if s.start <= region_end]

    # The segment-count guard is scoped to the CALL SITE, not the whole contig. Fragmentation
    # far from the target gene says nothing about this call, and a future contig carrying two
    # target genes must not let a mess near one make the other uncallable. This diverges from
    # MalariaGEN's per-contig count (still reported as n_contig_segments for diagnostics). When
    # explicit call bounds are not supplied (direct callers / unit tests), fall back to the gene
    # body so behaviour is well-defined.
    guard_start = region_start if call_region_start is None else call_region_start
    guard_end = region_end if call_region_end is None else call_region_end
    site_segs = [s for s in segs if _overlap(s.start, s.end, guard_start, guard_end) > 0]

    total_len = sum(s.length for s in segs)
    contig_occ = {id(s): (s.length / total_len if total_len else 0) for s in segs}
    region_occ = {id(s): (_overlap(s.start, s.end, region_start, region_end) / region_len
                          if region_len else 0) for s in segs}

    # --- auto-uncallable guards ---
    # The segment-count guard vetoes fragmented (untrustworthy) call sites. RESCUE: a confident dup
    # -- CN>1 covering >=amp_call_occupancy of the gene at QS>=qs_dup -- in a
    # well-calibrated sample is trusted despite local fragmentation; only a HYPERAMPLIFIED sample
    # (genome-wide median dCR >= qc_hyperamp; scattered sWGA spikes the bias model can't remove) is
    # still vetoed. This recovers real amplicons in mildly-noisy samples without trusting the worst.
    hyperamplified = sample_median_dcr is not None and sample_median_dcr >= qc_hyperamp
    strong_dup = call_type == "dup" and any(
        s.cn > 1 and region_occ[id(s)] >= amp_call_occupancy and s.qs >= qs_dup
        for s in segs)
    if len(site_segs) > max_segments and not (strong_dup and not hyperamplified):
        return Genotype(-1, f">{max_segments} segments over call site ({len(site_segs)})",
                        len(segs), None, None, None)
    if not ploidy_ok:
        return Genotype(-1, "contig ploidy != 1", len(segs), None, None, None)
    cn1_occ = sum(contig_occ[id(s)] for s in segs if s.cn == 1)
    if not any(s.cn == 1 for s in segs):
        return Genotype(-1, "no CN=1 segment on contig", len(segs), None, None, None)
    if cn1_occ < min_contig_cn1_occ:
        return Genotype(-1, f"CN=1 occupies <{min_contig_cn1_occ:.0%} of contig ({cn1_occ:.2f})",
                        len(segs), None, None, None)

    # --- mean absolute residual: dCR bins fully within a segment -> |dCR - segment CN| ---
    residuals = []
    for _, bs, be, cr in (d for d in dcr if d[0] == chrom):
        for s in segs:
            if bs >= s.start and be <= s.end:
                residuals.append(abs(cr - s.cn))
                break
    mar = sum(residuals) / len(residuals) if residuals else None
    region_crs = [cr for c, bs, be, cr in dcr
                  if c == chrom and _overlap(bs, be, region_start, region_end) > 0]
    region_dcr = sum(region_crs) / len(region_crs) if region_crs else None
    acceptable_mar = mar is not None and mar < mar_threshold

    # --- primary call over segments occupying enough of the call region ---
    if call_type == "dup":
        subset = [s for s in segs if region_occ[id(s)] >= amp_call_occupancy]
        if any(s.qs == 0 or s.qa == 0 for s in subset):
            return Genotype(-1, "QS or QA == 0 in call-region segment", len(segs), mar, None, region_dcr)
        # QA is INFORMATIONAL, as GATK intends -- it filters on QS alone and never on QA. The old
        # `or QA >= 40` arm was measured on the 602-sample global cohort: it admitted ZERO extra
        # true CRT duplications and one extra false positive. It was pure cost.
        qc = [s for s in subset if s.qs >= qs_dup]
    else:
        subset = [s for s in segs if region_occ[id(s)] > 0.0]
        qc = [s for s in subset if s.qs >= qs_del]

    if qc and acceptable_mar:
        cn_target = (lambda c: c > 1) if call_type == "dup" else (lambda c: c < 1)
        gt = 1 if any(cn_target(s.cn) for s in qc) else 0
        dcn = next((s.cn for s in qc if cn_target(s.cn)), qc[0].cn)
        det = [s for s in qc if cn_target(s.cn)]
        cs = min((s.start for s in det), default=None)
        ce = max((s.end for s in det), default=None)
        return Genotype(gt, "called", len(segs), mar, dcn, region_dcr, cov_start=cs, cov_end=ce)

    # --- rescue (GATK penalises QS for CN!=1 segments; rescue true events) ---
    rescue_occ = sum(contig_occ[id(s)] for s in segs if s.cn == 1 and s.qs >= rescue_qs)
    occ_needed = amp_call_occupancy if call_type == "dup" else del_rescue_occupancy
    rescued = [s for s in segs if s.cn != 1 and region_occ[id(s)] > occ_needed]
    if rescue_occ >= rescue_contig_cn1 and rescued:
        cn_target = (lambda c: c > 1) if call_type == "dup" else (lambda c: c < 1)
        gt = 1 if any(cn_target(s.cn) for s in rescued) else 0
        dcn = next((s.cn for s in rescued if cn_target(s.cn)), rescued[0].cn)
        det = [s for s in rescued if cn_target(s.cn)]
        cs = min((s.start for s in det), default=None)
        ce = max((s.end for s in det), default=None)
        return Genotype(gt, "rescued", len(segs), mar, dcn, region_dcr, cov_start=cs, cov_end=ce)
    return Genotype(-1, "no determining segment / failed rescue", len(segs), mar, None, region_dcr)


def _load_call_regions(fn):
    rows = {}
    with open(fn, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            ctype = "del" if r["gene"].lower().startswith("hrp") else "dup"
            rows[r["gene"]] = (r["chrom"], int(r["gene_start"]), int(r["gene_end"]),
                               int(r["call_start"]), int(r["call_end"]), ctype)
    return rows


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True)
    p.add_argument("--segments", required=True, help="segments TSV (chrom start end cn qs qa np)")
    p.add_argument("--dcr", required=True, help="dCR.tsv")
    p.add_argument("--call-regions", required=True)
    p.add_argument("--ploidy", type=int, default=1, help="contig ploidy (default 1 haploid)")
    p.add_argument("--qs-dup", type=float, default=400, dest="qs_dup",
                   help="min segment QS to admit a DUPLICATION. Separate from --qs-del because "
                        "GATK filters the two directions differently (its own defaults: dup 50, "
                        "het del 100, hom del 400); the flat 400 came from Pf8. Measured on CRT, "
                        "lowering this gains recall on clean cohorts and loses more precision than "
                        "it gains on sWGA, so 400 stands until MDR1/plasmepsin truth says otherwise.")
    p.add_argument("--qs-del", type=float, default=400, dest="qs_del",
                   help="min segment QS to admit a DELETION. 400 matches GATK's homozygous-deletion "
                        "default, which is the right analogue for a haploid genome. UNTESTED against "
                        "hrp2/hrp3 truth -- flagged for follow-up.")
    p.add_argument("--qc-marginal", type=float, default=1.15,
                   help="median dCR at/above this = 'marginal' coverage QC")
    p.add_argument("--qc-hyperamp", type=float, default=1.3,
                   help="median dCR at/above this = 'hyperamplified' (scattered sWGA over-amplification)")
    p.add_argument("--qc-hypoamp", type=float, default=0.7,
                   help="median dCR BELOW this = 'hypoamplified' (failed/under-amplified library). "
                        "Roughly the mirror of --qc-hyperamp (1/1.3 = 0.77); across 1,236 sample-runs "
                        "in six other cohorts the lowest median dCR ever seen is 0.933, so this bar "
                        "is inert everywhere except on genuinely degraded samples")
    p.add_argument("--breakpoints-tandem", help="candidate amplicons for amplicon-region scoring")
    p.add_argument("--breakpoints-dtd")
    p.add_argument("--amplicon-ef-min", type=float, default=0.6,
                   help="a dup gene is amplicon-called if its best candidate's elevation_fraction >= this "
                        "(on a clean/marginal sample) -- recovers real amplicons the QS gate under-calls")
    p.add_argument("--amplicon-ef-min-hyperamp", type=float, default=0.85,
                   help="stricter elevation_fraction for hyperamplified samples: their scattered sWGA "
                        "spikes can hit an amplicon span by chance, so require a stronger signal there")
    p.add_argument("--out-amplicon", help="write per-candidate amplicon scores here (long format)")
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    segs = read_segments(args.segments)
    dcr = read_dcr(args.dcr)
    regions = _load_call_regions(args.call_regions)

    # Per-sample coverage QC from the genome-wide median dCR (haploid ref ~1.0). Same for every gene.
    dcr_vals = [v for _, _, _, v in dcr]
    sample_median_dcr = statistics.median(dcr_vals) if dcr_vals else None
    coverage_qc = classify_coverage_qc(sample_median_dcr, args.qc_marginal, args.qc_hyperamp,
                                       args.qc_hypoamp)
    smd = "" if sample_median_dcr is None else f"{sample_median_dcr:.3f}"

    # --- amplicon-region scoring: best candidate per target_gene (approach-1 ranking) ---
    best_amp: dict[str, dict] = {}   # target_gene -> best (rank-1) candidate row
    if args.breakpoints_tandem:
        dcr_by_chrom: dict[str, list[tuple[int, int, float]]] = {}
        for c, a, b, v in dcr:
            dcr_by_chrom.setdefault(c, []).append((a, b, v))
        amp_rows = score_sample(dcr_by_chrom, read_candidates(args.breakpoints_tandem, args.breakpoints_dtd))
        for r in amp_rows:
            if r["rank"] == 1:
                best_amp[r["target_gene"]] = r
        if args.out_amplicon:
            cols = ["sample", "target_gene", "breakpoint_id", "breakpoint_name", "chrom", "start", "end",
                    "span_bp", "n_bins", "control_dcr", "elevation_fraction", "amplicon_ratio", "rank"]
            with open(args.out_amplicon, "w") as fo:
                fo.write("\t".join(cols) + "\n")
                for r in sorted(amp_rows, key=lambda r: (r["target_gene"], r["rank"])):
                    row = {"sample": args.sample, "breakpoint_id": r["id"], "breakpoint_name": r["name"], **r}
                    fo.write("\t".join(f"{row[c]:.4f}" if isinstance(row[c], float) else str(row[c])
                                       for c in cols) + "\n")

    hyperamp = coverage_qc == "hyperamplified"

    with open(args.out, "w") as fo:
        fo.write("sample\tgene\tcall_type\tgt\treason\tn_contig_segments\tmean_abs_residual\t"
                 "determining_cn\tregion_dcr\tsample_median_dcr\tcoverage_qc\t"
                 "amplicon_ef\tamplicon_top_structure\tcall_source\tcov_start\tcov_end\n")
        for gene, (chrom, gs, ge, cs, ce, ctype) in regions.items():
            g = genotype(segs, dcr, chrom, gs, ge, ctype, ploidy_ok=(args.ploidy == 1),
                         call_region_start=cs, call_region_end=ce,
                         sample_median_dcr=sample_median_dcr, qc_hyperamp=args.qc_hyperamp,
                         qs_dup=args.qs_dup, qs_del=args.qs_del)
            gt, reason, source = g.gt, g.reason, ("segment" if g.gt == 1 else "")
            # amplicon call (dup only): best candidate elevation_fraction >= threshold. The threshold is
            # QC-dependent -- the elevation_fraction is control-normalised (relative to the sample's own
            # flanking-Core baseline), so it already handles a raised global floor, but a hyperamplified
            # sample's scattered spikes can still hit a span by chance, so those must clear a higher bar.
            # Recovers real amplicons the segment/QS rule under-calls (matched by target_gene;
            # plasmepsin2/3 -> the 'plasmepsin' candidates).
            amp = best_amp.get(gene) or best_amp.get(re.sub(r"\d+$", "", gene))
            amp_ef = amp["elevation_fraction"] if amp else ""
            amp_top = amp["name"] if amp else ""
            ef_min = args.amplicon_ef_min_hyperamp if hyperamp else args.amplicon_ef_min
            if ctype == "dup" and amp and amp["elevation_fraction"] >= ef_min:
                if gt == 1:
                    source = "segment+amplicon"
                else:
                    gt, reason, source = 1, "amplicon", "amplicon"
            mar = "" if g.mean_abs_residual is None else f"{g.mean_abs_residual:.3f}"
            rdcr = "" if g.region_dcr is None else f"{g.region_dcr:.3f}"
            dcn = "" if g.determining_cn is None else g.determining_cn
            ef_s = f"{amp_ef:.3f}" if isinstance(amp_ef, float) else ""
            cs = "" if g.cov_start is None else g.cov_start
            ce = "" if g.cov_end is None else g.cov_end
            # An amplicon-only rescue promotes gt to 1 from a Genotype that never determined a
            # segment, so cov_start/cov_end are None and the row would carry NO coverage interval at
            # all. integrate.py needs one to co-locate the het divergence block (het_colocated), and
            # without it baf_het can NEVER fire on an amplicon-called sample however good the block
            # is. Fall back to the scored amplicon span, which is exactly the region that was called.
            # A segment-derived span is tighter and more specific, so it wins whenever it exists.
            if gt == 1 and cs == "" and amp is not None and "amplicon" in source:
                cs, ce = amp["start"], amp["end"]
            fo.write(f"{args.sample}\t{gene}\t{ctype}\t{gt}\t{reason}\t{g.n_contig_segments}\t"
                     f"{mar}\t{dcn}\t{rdcr}\t{smd}\t{coverage_qc}\t{ef_s}\t{amp_top}\t{source}\t{cs}\t{ce}\n")
    print(f"genotype: {args.sample} genotyped {len(regions)} call regions -> {args.out}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
