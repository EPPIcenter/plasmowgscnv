"""Rule-based gCNV genotyper -- an automated form of MalariaGEN's manual-curation step.

Based on the MalariaGEN Pf8 supplementary rule and its cnv_coverage_genotype_caller notebook, as a
pure function with no manual step. From the raw coverage outputs (segments.vcf -> a segments TSV,
and dCR.tsv), it emits a genotype GT in {-1 uncallable, 0 not amplified/deleted, 1
amplified/deleted} per (sample, gene) call region. Occupancy is measured against the gene body.

Auto -1 (uncallable) if any of:
  * number of segments over the call site > max_segments (8), which rejects noisy, over-segmented
    sWGA profiles (a real event is a few clean segments). Exception: a confident dup (CN>1 covering
    the gene at QS>=qs_dup) bypasses this guard unless the sample is hyperamplified;
  * contig ploidy != 1 (non-haploid);
  * no CN=1 segment, or CN=1 occupies < 80% of the contig (too much CN!=1 == noise).

A per-sample coverage-QC label (hypoamplified / pass / marginal / hyperamplified) is derived from
the genome-wide median dCR (haploid ref -> ~1.0). Hyperamplified samples (median dCR >= 1.3) carry
scattered sWGA over-amplification that the bias model cannot remove. Hypoamplified samples (median
dCR < 0.7) have a dCR track near the floor, so every region reads as depleted. integrate lowers the
confidence of calls on both.

Amplification: over segments occupying >= 75% of the gene, if any has QS or QA == 0 -> -1; else
pass segments with QS >= qs_dup (QA is informational only, as in GATK). If a pass segment exists and
mean-abs-residual (dCR, segment CN) < 0.3, GT=1 iff a pass segment has CN > 1. Otherwise rescue: if
CN=1 & QS>=1000 segments occupy >= 80% of the contig and a CN!=1 segment occupies > 75% of the gene,
GT=1 iff CN>1; else -1.

Deletion: only segments that start before the gene's end (subtelomeric noise lies beyond it).
Segments with any gene overlap and QS >= qs_del; rescue uses a 20% occupancy. GT=1 iff CN < 1.

A dup gene is also called when its best curated amplicon is elevated enough (see main()).
"""

from __future__ import annotations

import argparse
import csv
import re
import statistics
import sys
from dataclasses import dataclass

from pf_cnv.amplicon import read_candidates, score_sample, write_scores


def classify_coverage_qc(median_dcr: float | None, marginal: float, hyperamp: float,
                         hypoamp: float = 0.7) -> str:
    """Per-sample coverage quality from the genome-wide median dCR (haploid ref ~1.0).

    The low tail is a failure mode of its own: dCR normalises a haploid genome to ~1.0, so a
    genome-wide median well under 1.0 means the whole track sits near the floor and every target
    region reads as depleted. `hypoamp` roughly mirrors `hyperamp` (1/1.3 = 0.77).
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
    # extent (min start, max end) of the determining segments, i.e. where the coverage call sits.
    # integrate uses it to co-locate a het divergence block. None unless gt == 1.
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
    # Separate bars per direction, because GATK also filters them differently (its defaults: dup 50,
    # het del 100, hom del 400). 400 is the Pf8 value. Lowering qs_dup gains recall but costs
    # precision, most of all on sWGA data.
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

    # The segment-count guard is scoped to the call site, not the whole contig (MalariaGEN counts
    # per contig; that count is reported as n_contig_segments). Fragmentation far from the target
    # gene says nothing about this call. Without explicit call bounds, use the gene body.
    guard_start = region_start if call_region_start is None else call_region_start
    guard_end = region_end if call_region_end is None else call_region_end
    site_segs = [s for s in segs if _overlap(s.start, s.end, guard_start, guard_end) > 0]

    total_len = sum(s.length for s in segs)
    contig_occ = {id(s): (s.length / total_len if total_len else 0) for s in segs}
    region_occ = {id(s): (_overlap(s.start, s.end, region_start, region_end) / region_len
                          if region_len else 0) for s in segs}

    # --- auto-uncallable guards ---
    # The segment-count guard vetoes fragmented (untrustworthy) call sites. Exception: a confident
    # dup -- CN>1 covering >=amp_call_occupancy of the gene at QS>=qs_dup -- is trusted despite local
    # fragmentation, unless the sample is hyperamplified, where scattered sWGA spikes can fake one.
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
        # QA is informational: GATK filters on QS alone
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
                   help="min segment QS to admit a duplication. Separate from --qs-del because "
                        "GATK filters the two directions differently (its own defaults: dup 50, "
                        "het del 100, hom del 400); 400 is the Pf8 value. Lowering this gains recall "
                        "but costs precision, most of all on sWGA data.")
    p.add_argument("--qs-del", type=float, default=400, dest="qs_del",
                   help="min segment QS to admit a deletion. 400 matches GATK's homozygous-deletion "
                        "default, the right analogue for a haploid genome.")
    p.add_argument("--qc-marginal", type=float, default=1.15,
                   help="median dCR at/above this = 'marginal' coverage QC")
    p.add_argument("--qc-hyperamp", type=float, default=1.3,
                   help="median dCR at/above this = 'hyperamplified' (scattered sWGA over-amplification)")
    p.add_argument("--qc-hypoamp", type=float, default=0.7,
                   help="median dCR below this = 'hypoamplified' (failed/under-amplified library). "
                        "Roughly the mirror of --qc-hyperamp (1/1.3 = 0.77)")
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

    # Per-sample coverage QC from the genome-wide median dCR (haploid ref ~1.0); same for every gene.
    dcr_vals = [v for _, _, _, v in dcr]
    sample_median_dcr = statistics.median(dcr_vals) if dcr_vals else None
    coverage_qc = classify_coverage_qc(sample_median_dcr, args.qc_marginal, args.qc_hyperamp,
                                       args.qc_hypoamp)
    smd = "" if sample_median_dcr is None else f"{sample_median_dcr:.3f}"

    # --- amplicon-region scoring: best candidate per target_gene ---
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
            write_scores(args.out_amplicon, args.sample, amp_rows)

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
            # Amplicon call (dup only): best candidate elevation_fraction >= threshold. It catches
            # amplicons the segment/QS rule under-calls. elevation_fraction is normalised to the sample's
            # own flanking Core, so a raised global floor is already handled, but the scattered spikes of
            # a hyperamplified sample can still hit a span by chance, so those need a higher bar.
            # Matched by target_gene; plasmepsin2/3 -> the 'plasmepsin' candidates.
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
            # An amplicon-only call has no determining segment, so use the scored amplicon span as its
            # coverage interval: integrate.py needs one to co-locate the het divergence block. A
            # segment-derived span is more specific, so it wins when it exists.
            if gt == 1 and cs == "" and amp is not None and "amplicon" in source:
                cs, ce = amp["start"], amp["end"]
            fo.write(f"{args.sample}\t{gene}\t{ctype}\t{gt}\t{reason}\t{g.n_contig_segments}\t"
                     f"{mar}\t{dcn}\t{rdcr}\t{smd}\t{coverage_qc}\t{ef_s}\t{amp_top}\t{source}\t{cs}\t{ce}\n")
    print(f"genotype: {args.sample} genotyped {len(regions)} call regions -> {args.out}",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
