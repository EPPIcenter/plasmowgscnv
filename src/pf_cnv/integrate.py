"""Integrate the orthogonal lines of evidence into a final call + concordance class.

Per (sample, gene) it gathers:
  * coverage  -- rule-based gCNV genotype (genotype.py): GT in {-1 uncallable, 0 no, 1 amp/del}
  * het       -- heterozygosity block present (hetblock.py), VALID ONLY IF MONOCLONAL (Fws)
  * faceaway  -- everted-pair proportion at curated breakpoints (>=0.025 with >=40 reads => 1;
                 0 < p < 0.025 => missing; else 0), max over the gene's breakpoints
  * naivecov  -- naive coverage-ratio block overlapping the call region (corroboration)

and emits a concordance class implementing the evidence truth table, so disagreements are
surfaced rather than averaged away:

  cov het fa | class
   1   1   1 | concordant_divergent_dup         (highest confidence)
   1   0   1 | dup_identical_copies             (het would miss it)
   0   1   0 | collapsed_paralog_or_mismapping  (NOT a duplication)
   0   0   1 | chimera_artifact                 (sWGA phi29)
   1   1   0 | dup_repeat_embedded_junction

het is only counted when the sample is monoclonal (in a polyclonal infection ~0.5-VAF sites are
mixed strains, not duplicated copies). naivecov is corroboration, not a primary line.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

# gene -> faceaway target_gene label (hrp2/hrp3 are deletions -> no faceaway)
FACEAWAY_TARGET = {
    "CRT": "CRT", "MDR1": "MDR1", "GCH1": "GCH1",
    "plasmepsin2": "plasmepsin", "plasmepsin3": "plasmepsin",
}


def _glob(spec: str, pattern: str) -> list[str]:
    p = Path(spec)
    if p.is_dir():
        return [str(x) for x in sorted(p.glob(pattern))]
    return [spec]


def _open(fn, newline=""):
    fn = str(fn)
    if fn.endswith(".gz"):
        return gzip.open(fn, "rt", newline=newline)
    return open(fn, newline=newline)


def load_genotype(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "*.gt.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {"gt": int(r["gt"]), "call_type": r["call_type"],
                                                 "region_dcr": r.get("region_dcr", ""),
                                                 "sample_median_dcr": r.get("sample_median_dcr", ""),
                                                 "coverage_qc": r.get("coverage_qc", "")}
    return out


def load_hetblock(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "*.het_summary.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "present": r.get("present", "") == "True",
                    "monoclonal": r.get("monoclonal", "unknown"),
                    "fws": r.get("fws", ""),
                    "median_vaf": r.get("median_vaf", ""),
                }
    return out


def load_faceaway(spec, prop_thr: float, min_reads: int) -> dict[tuple[str, str], dict]:
    """Per (sample, target_gene): max faceaway proportion + reads at that breakpoint."""
    best: dict[tuple[str, str], dict] = {}
    for fn in _glob(spec, "*.faceaway.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["kind"] != "faceaway":
                    continue
                prop = r["proportion"]
                if prop == "":
                    continue
                prop = float(prop)
                key = (r["sample"], r["target_gene"])
                if key not in best or prop > best[key]["proportion"]:
                    best[key] = {"proportion": prop, "n_reads": int(r["n_reads"]),
                                 "breakpoint_id": r["breakpoint_id"]}
    # -> call
    out = {}
    for key, v in best.items():
        p, reads = v["proportion"], v["n_reads"]
        if p >= prop_thr and reads >= min_reads:
            call = 1
        elif 0 < p < prop_thr:
            call = -1  # missing / ambiguous
        else:
            call = 0
        out[key] = {**v, "call": call}
    return out


def load_naivecov(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "naivecov_summary.tsv*"):
        with _open(fn) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "call": r["call"],
                    "in_call_region": r.get("in_call_region", "") == "True",
                    "covers_gene": r.get("covers_gene", "") == "True",
                    "block_median_ratio": r.get("block_median_ratio", ""),
                }
    return out


def load_delbreak(spec) -> dict[tuple[str, str], dict]:
    out = {}
    for fn in _glob(spec, "*.delbreak.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[(r["sample"], r["gene"])] = {
                    "deletion_present": r.get("deletion_present", "") == "True",
                    "deletion_type": r.get("deletion_type", ""),
                    "breakpoint_region": r.get("breakpoint_region", ""),
                }
    return out


# deletion_type values that constitute a confirmed breakpoint mechanism
_CONFIRMED_DEL_TYPES = {
    "Chromosome 11 recombination", "Chromosome 5 recombination", "Telomere healing",
}


def concordance(cov: int, het: bool | None, fa: int, call_type: str) -> tuple[str, str, str]:
    """Return (concordance_class, final_call, confidence) from the three primary lines.
    cov: -1/0/1 ; het: True/False/None(NA-polyclonal/absent-data) ; fa: -1/0/1."""
    cb = cov == 1
    hb = het is True
    fb = fa == 1

    if call_type == "del":
        # deletions: coverage is the primary line; faceaway/het not applicable
        if cov == 1:
            return "deletion_coverage", "deletion", "moderate"
        if cov == 0:
            return "no_deletion", "no_call", "moderate"
        return "uncallable", "no_call", "low"

    # amplifications -- the truth table
    key = (cb, hb, fb)
    table = {
        (True, True, True):   ("concordant_divergent_dup", "amplification", "high"),
        (True, False, True):  ("dup_identical_copies", "amplification", "high"),
        (True, True, False):  ("dup_repeat_embedded_junction", "amplification", "moderate"),
        (False, True, True):  ("dup_no_coverage", "amplification", "moderate"),
        (True, False, False): ("coverage_only", "amplification_tentative", "low"),
        (False, True, False): ("collapsed_paralog_or_mismapping", "no_call", "low"),
        (False, False, True): ("chimera_artifact", "no_call", "low"),
        (False, False, False): ("no_evidence", "no_call", "high"),
    }
    if key in table:
        return table[key]
    return "discordant", "no_call", "low"


def integrate(genotype, hetblock, faceaway, naivecov, delbreak, genes, prop_thr, min_reads):
    samples = sorted({s for (s, g) in genotype} | {s for (s, g) in hetblock}
                     | {s for (s, g) in naivecov} | {s for (s, g) in faceaway}
                     | {s for (s, g) in delbreak})
    rows = []
    for s in samples:
        for gene in genes:
            gt = genotype.get((s, gene))
            call_type = gt["call_type"] if gt else ("del" if gene.lower().startswith("hrp") else "dup")
            cov = gt["gt"] if gt else -1
            coverage_qc = gt.get("coverage_qc", "") if gt else ""
            sample_median_dcr = gt.get("sample_median_dcr", "") if gt else ""

            het = hetblock.get((s, gene))
            if het is None:
                het_val = None
            elif het["monoclonal"] == "False":
                het_val = None  # polyclonal -> het not interpretable
            else:
                het_val = het["present"]

            fa_key = (s, FACEAWAY_TARGET.get(gene))
            fa = faceaway.get(fa_key)
            fa_call = fa["call"] if fa else 0
            nc = naivecov.get((s, gene))
            db = delbreak.get((s, gene))

            deletion_type = db["deletion_type"] if db else ""
            breakpoint_region = db["breakpoint_region"] if db else ""

            if call_type == "del":
                # a deletion needs coverage + breakpoint evidence (Hathaway 2024 / MalariaGEN):
                db_confirmed = bool(db and db["deletion_type"] in _CONFIRMED_DEL_TYPES)
                db_coverage = bool(db and db["deletion_present"])
                # naivecov is a coverage line for deletions only when its del block COVERS the gene
                # (overlaps the gene body) -- same "must hit the gene, not just be in the window" rule
                # as the dup path. A confirmed breakpoint still governs the final call.
                nc_supports = bool(nc and nc["call"] == "del" and nc["covers_gene"])
                if db_confirmed:
                    cls, final, conf = deletion_type, "deletion", "high"
                elif db_coverage or cov == 1 or nc_supports:
                    cls, final, conf = "deletion_coverage_no_breakpoint", "no_call", "low"
                else:
                    cls, final, conf = "no_deletion", "no_call", "moderate"
                n_lines = sum([cov == 1, db_coverage, db_confirmed, nc_supports])
            else:
                cls, final, conf = concordance(cov, het_val, fa_call, call_type)
                # naivecov counts as a supporting line only when its dup block actually COVERS the
                # gene (encompasses the gene body), not merely that some block was the longest one in
                # the wide call window -- a longest-in-window block can sit entirely off the gene.
                nc_supports = bool(nc and nc["call"] == "dup" and nc["covers_gene"])
                n_lines = sum([cov == 1, het_val is True, fa_call == 1, nc_supports])

            # Coverage-QC downgrade: on a HYPERAMPLIFIED sample (scattered sWGA over-amplification
            # the bias model can't remove), a coverage-supported dup is suspect -- a spurious spike
            # can masquerade as an amplicon -- so knock confidence down one notch. Deletions (dCR~0)
            # are unaffected by upward amplification, so this touches dup calls only.
            if call_type == "dup" and coverage_qc == "hyperamplified" and cov == 1:
                conf = {"high": "moderate", "moderate": "low", "low": "low"}[conf]

            rows.append({
                "sample": s, "gene": gene, "call_type": call_type,
                "coverage_gt": cov,
                "het_present": ("" if het_val is None else str(het_val)),
                "het_monoclonal": (het["monoclonal"] if het else ""),
                "faceaway_prop": (f"{fa['proportion']:.4f}" if fa else ""),
                "faceaway_call": fa_call,
                "naivecov_call": (nc["call"] if nc else ""),
                "naivecov_in_region": (str(nc["in_call_region"]) if nc else ""),
                "naivecov_covers_gene": (str(nc["covers_gene"]) if nc else ""),
                "deletion_type": deletion_type,
                "breakpoint_region": breakpoint_region,
                "n_supporting_lines": n_lines,
                "concordance_class": cls,
                "final_call": final,
                "confidence": conf,
                "sample_median_dcr": sample_median_dcr,
                "coverage_qc": coverage_qc,
            })
    return rows


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--genotype", help="dir/file of *.gt.tsv (coverage genotypes)")
    p.add_argument("--hetblock", help="dir/file of *.het_summary.tsv")
    p.add_argument("--faceaway", help="dir/file of *.faceaway.tsv")
    p.add_argument("--naivecov", help="naivecov_summary.tsv")
    p.add_argument("--delbreak", help="dir/file of *.delbreak.tsv (hrp2/hrp3 deletion breakpoints)")
    p.add_argument("--call-regions", required=True)
    p.add_argument("--faceaway-proportion-threshold", type=float, default=0.025)
    p.add_argument("--faceaway-min-reads", type=int, default=40)
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)

    genes = []
    with open(args.call_regions, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes.append(r["gene"])

    gt = load_genotype(args.genotype) if args.genotype else {}
    het = load_hetblock(args.hetblock) if args.hetblock else {}
    fa = load_faceaway(args.faceaway, args.faceaway_proportion_threshold, args.faceaway_min_reads) if args.faceaway else {}
    nc = load_naivecov(args.naivecov) if args.naivecov else {}
    db = load_delbreak(args.delbreak) if args.delbreak else {}

    rows = integrate(gt, het, fa, nc, db, genes, args.faceaway_proportion_threshold, args.faceaway_min_reads)
    cols = ["sample", "gene", "call_type", "coverage_gt", "het_present", "het_monoclonal",
            "faceaway_prop", "faceaway_call", "naivecov_call", "naivecov_in_region",
            "naivecov_covers_gene", "deletion_type", "breakpoint_region",
            "n_supporting_lines", "concordance_class", "final_call", "confidence",
            "sample_median_dcr", "coverage_qc"]
    with open(args.out, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r[c]) for c in cols) + "\n")

    n_amp = sum(1 for r in rows if r["final_call"] == "amplification")
    print(f"integrate: {len(rows)} (sample,gene) calls; {n_amp} amplifications", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
