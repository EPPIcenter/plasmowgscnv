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
   0   1   0 | het_only_dup                     (amplification, low; blacklist-filtered het)
   0   0   1 | chimera_artifact                 (sWGA phi29)
   1   1   0 | dup_repeat_embedded_junction

het is only counted when the sample is monoclonal (in a polyclonal infection ~0.5-VAF sites are
mixed strains, not duplicated copies) AND survives the paralog/tandem-repeat artifact blacklist;
a het block clearing both is trusted divergent-copy evidence even without coverage support.
naivecov is corroboration, not a primary line.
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
                                                 "coverage_qc": r.get("coverage_qc", ""),
                                                 "amplicon_ef": r.get("amplicon_ef", ""),
                                                 "amplicon_top_structure": r.get("amplicon_top_structure", ""),
                                                 "call_source": r.get("call_source", "")}
    return out


def load_faceaway_raw(spec) -> list[dict]:
    """Every faceaway breakpoint row (not just the per-gene best) -- feeds breakpoints.tsv."""
    rows = []
    for fn in _glob(spec, "*.faceaway.tsv"):
        with open(fn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("kind") != "faceaway":
                    continue
                rows.append(r)
    return rows


def _copy_estimate(region_dcr: str, ploidy: int = 1) -> str:
    """Integer copy-number estimate from the region's median dCR (haploid ref: dCR ~ copy number).
    Blank when no dCR. Used for every gene, and is the primary readout for the GCH1 tandem array."""
    if region_dcr in ("", None):
        return ""
    try:
        return str(max(0, round(float(region_dcr) * ploidy)))
    except ValueError:
        return ""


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
        # het-only: a divergence block with no coverage support. Historically called
        # collapsed_paralog_or_mismapping -> no_call, on the assumption het-without-coverage was a
        # mapping artifact. That FP source (collapsed paralogs / tandem repeats) is now removed
        # upstream by the het artifact blacklist (assets/het_artifact_blacklist.bed) + the
        # monoclonality gate, so a surviving block is trustworthy divergent-copy evidence -> a
        # (low-confidence, single-line) amplification. Recurs on hyperamplified samples whose
        # coverage is too noisy to call but whose VAF-based het block is intact.
        (False, True, False): ("het_only_dup", "amplification", "low"),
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
            region_dcr = gt.get("region_dcr", "") if gt else ""
            amplicon_ef = gt.get("amplicon_ef", "") if gt else ""
            amplicon_top_structure = gt.get("amplicon_top_structure", "") if gt else ""
            call_source = gt.get("call_source", "") if gt else ""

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

            # GCH1 array exception: GCH1 is a tandem CN array, not a binary dup -- an amplification is
            # reported as an 'array_amplification' with the copy_estimate as the primary readout.
            copy_estimate = _copy_estimate(region_dcr)
            if gene == "GCH1" and final.startswith("amplification"):
                final = "array_amplification"

            rows.append({
                "sample": s, "gene": gene, "call_type": call_type,
                "coverage_gt": cov,
                "region_dcr": region_dcr,
                "copy_estimate": copy_estimate,
                "call_source": call_source,
                "amplicon_ef": amplicon_ef,
                "amplicon_top_structure": amplicon_top_structure,
                "het_present": ("" if het_val is None else str(het_val)),
                "het_monoclonal": (het["monoclonal"] if het else ""),
                "het_median_vaf": (het["median_vaf"] if het else ""),
                "faceaway_prop": (f"{fa['proportion']:.4f}" if fa else ""),
                "faceaway_call": fa_call,
                "faceaway_breakpoint": (fa["breakpoint_id"] if fa else ""),
                "naivecov_call": (nc["call"] if nc else ""),
                "naivecov_in_region": (str(nc["in_call_region"]) if nc else ""),
                "naivecov_covers_gene": (str(nc["covers_gene"]) if nc else ""),
                "naivecov_ratio": (nc["block_median_ratio"] if nc else ""),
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


# --- tidy output tables (replaces the old single wide integrated_calls.tsv) ---
CALLS_COLS = ["sample", "gene", "call_type", "final_call", "confidence", "concordance_class",
              "n_supporting_lines", "copy_estimate", "call_source", "coverage_qc", "sample_median_dcr"]
EVIDENCE_COLS = ["sample", "gene", "line", "call", "value", "detail"]
BREAKPOINTS_COLS = ["sample", "target_gene", "breakpoint_id", "chrom", "n_reads", "proportion", "n_evidence"]


def evidence_rows(row: dict) -> list[dict]:
    """Explode one integrated (sample,gene) row into long-format evidence lines -- one per line of
    evidence that actually has data. `call` is the per-line verdict (1 support / 0 against /
    -1 ambiguous / NA not-interpretable), `value` its key numeric, `detail` free-text context."""
    s, g = row["sample"], row["gene"]
    out = []

    def add(line, call, value, detail):
        out.append({"sample": s, "gene": g, "line": line, "call": call, "value": value, "detail": detail})

    # coverage (gCNV) -- always present when the sample was genotyped
    if row["coverage_gt"] != -1 or row["region_dcr"] != "":
        add("coverage", row["coverage_gt"], row["region_dcr"],
            f"copy~{row['copy_estimate']}; qc={row['coverage_qc']}; source={row['call_source']}")
    # amplicon-region elevation (dup only)
    if row["amplicon_ef"] != "":
        add("amplicon", 1 if "amplicon" in row["call_source"] else 0, row["amplicon_ef"],
            row["amplicon_top_structure"])
    # heterozygosity block (only interpretable when monoclonal)
    if row["het_present"] != "" or row["het_monoclonal"] != "":
        hcall = "NA" if row["het_present"] == "" else (1 if row["het_present"] == "True" else 0)
        add("het", hcall, row["het_median_vaf"], f"monoclonal={row['het_monoclonal']}")
    # faceaway everted-pair proportion at the gene's best breakpoint
    if row["faceaway_prop"] != "" or row["faceaway_call"]:
        add("faceaway", row["faceaway_call"], row["faceaway_prop"], row["faceaway_breakpoint"])
    # naivecov coverage-ratio block
    if row["naivecov_call"] != "":
        add("naivecov", 1 if row["naivecov_covers_gene"] == "True" else 0, row["naivecov_ratio"],
            f"{row['naivecov_call']}; covers_gene={row['naivecov_covers_gene']}; in_region={row['naivecov_in_region']}")
    # delbreak deletion breakpoint mechanism (del genes)
    if row["deletion_type"] != "" or row["breakpoint_region"] != "":
        add("delbreak", 1 if row["deletion_type"] in _CONFIRMED_DEL_TYPES else 0, "",
            f"{row['deletion_type']}; {row['breakpoint_region']}".strip("; "))
    return out


def _write_tsv(path: Path, cols: list[str], rows: list[dict]) -> None:
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def concat_amplicon(spec, out: Path) -> int:
    """Concatenate the per-sample *.amplicon_scores.tsv into one long table (single header)."""
    files = _glob(spec, "*.amplicon_scores.tsv")
    header = None
    n = 0
    with open(out, "w") as fo:
        for fn in files:
            with open(fn) as fh:
                lines = fh.read().splitlines()
            if not lines:
                continue
            if header is None:
                header = lines[0]
                fo.write(header + "\n")
            for l in lines[1:]:
                fo.write(l + "\n")
                n += 1
    if header is None:
        _write_tsv(out, ["sample", "target_gene", "breakpoint_id", "elevation_fraction", "rank"], [])
    return n


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--genotype", help="dir/file of *.gt.tsv (coverage genotypes)")
    p.add_argument("--hetblock", help="dir/file of *.het_summary.tsv")
    p.add_argument("--faceaway", help="dir/file of *.faceaway.tsv")
    p.add_argument("--naivecov", help="naivecov_summary.tsv")
    p.add_argument("--delbreak", help="dir/file of *.delbreak.tsv (hrp2/hrp3 deletion breakpoints)")
    p.add_argument("--amplicon", help="dir/file of *.amplicon_scores.tsv (collected into one table)")
    p.add_argument("--call-regions", required=True)
    p.add_argument("--faceaway-proportion-threshold", type=float, default=0.025)
    p.add_argument("--faceaway-min-reads", type=int, default=40)
    p.add_argument("--outdir", default=".", help="directory for the tidy output tables")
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

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # 1. calls.tsv -- headline decision per (sample, gene)
    _write_tsv(outdir / "calls.tsv", CALLS_COLS, rows)
    # 2. evidence.tsv -- long-format, one row per line of evidence with data
    ev = [e for r in rows for e in evidence_rows(r)]
    _write_tsv(outdir / "evidence.tsv", EVIDENCE_COLS, ev)
    # 3. breakpoints.tsv -- raw everted-pair (faceaway) evidence at every candidate junction
    bp = load_faceaway_raw(args.faceaway) if args.faceaway else []
    _write_tsv(outdir / "breakpoints.tsv", BREAKPOINTS_COLS, bp)
    # 4. amplicon_scores.tsv -- collected per-candidate amplicon scores across all samples
    n_amp_scores = concat_amplicon(args.amplicon, outdir / "amplicon_scores.tsv") if args.amplicon else 0

    n_pos = sum(1 for r in rows if r["final_call"] in ("amplification", "array_amplification", "deletion"))
    print(f"integrate: {len(rows)} (sample,gene) calls, {n_pos} positive; "
          f"{len(ev)} evidence rows; {len(bp)} breakpoint rows; {n_amp_scores} amplicon scores "
          f"-> {outdir}/", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
