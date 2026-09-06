#!/usr/bin/env python3
"""Build the het-artifact blacklist consumed by hetblock (params.het_artifact_blacklist_fnp).

Whole-genome (NOT scoped to the current call windows) so that adding a new call region to
call_regions.onebased.tsv needs no rebuild. Emits three assets:

  assets/tandem_repeats.bed        -- INPUT, committed source: curated tandem-repeat mask (BED3).
  assets/paralog_genes.bed         -- OUTPUT: genes in known P. falciparum multigene / paralog
                                      families, matched from the GFF (see PARALOG_PATTERNS below).
                                      Name column = gene_id|description, so the list is auditable
                                      and hand-editable.
  assets/het_artifact_blacklist.bed-- OUTPUT: merge(tandem_repeats UNION paralog_genes). This is
                                      what hetblock loads to hard-exclude artifact positions, so a
                                      collapsed-paralog / tandem-repeat mismapping pileup cannot
                                      masquerade as a divergent-copy (duplication) het block.

Why these families: de-novo het over the wide call windows was firing in truth-negative samples
because reads from paralogous copies (e.g. the chr7 HSP90/HSP86/HSP110 cluster upstream of CRT)
and tandem repeats mismap and stack up at ~0.3-0.5 VAF -- indistinguishable from a real divergent
duplication on VAF alone. These families are the recurring P. falciparum mismapping sources; edit
PARALOG_PATTERNS (or append rows to paralog_genes.bed by hand) to extend the set.

Validated on a 22-sample validation set (CRT, de-novo vaf_low=0.2): all 3 truth-positive dups
retained, 14/15 truth-negatives removed (the survivor is a polyclonal 21x-pileup already gated by
require_monoclonal downstream).
"""
from __future__ import annotations

import argparse
import re

# Known P. falciparum paralogous / multigene / hypervariable families, matched
# case-insensitively against the GFF gene description.
PARALOG_PATTERNS = [
    r"erythrocyte membrane protein",   # var / PfEMP1
    r"\bPfEMP1\b",
    r"\brifin\b", r"\bRIF\b",
    r"\bstevor\b",
    r"\bsurfin\b", r"surface-associated interspersed",
    r"exported protein",               # PHIST / hyp exported families
    r"\bPHIST\b",
    r"heat shock protein",             # HSP90/86/110/70 paralog cluster
    r"acyl-CoA synthetase",
    r"cytoadherence linked asexual",   # CLAG / RhopH1 family (clag2/3.1/3.2/8/9)
    r"\bpseudogene\b",
    # RESA family (RESA / RESA2 / RESA3 / RESA-like). Added 2026-09-01: these are paralogous and
    # were the ONLY unmatched gene at the recurrent chr01:93-102 kb het-artifact locus (15/18
    # surviving false-het sites sat inside PF3D7_0102200 RESA), and the same family was the
    # "RESA2 blacklist hole" that fractured the chr11 divergence block.
    r"ring-infected erythrocyte surface antigen",
    r"\bRESA\b",
    # RUF6: a multi-copy ncRNA family in the var-gene clusters. Added 2026-09-01 -- every
    # de-novo everted "novel junction" in the 94-sample cohort sat in chr07:521-577 kb with
    # anchors on PfEMP1 / rifin / RUF6 family members, i.e. collapsed-paralog mismapping.
    r"RNA of unknown function RUF6",
    r"\bRUF6\b",
    # DBLMSP / DBLMSP2 only (Pf3D7_10_v3:1,412,641-1,416,363 and 1,432,498-1,434,786). Added
    # 2026-09-03 (NJH): these two are true paralogs of each other with well-known cross-mapping.
    # The rest of the chr10 MSP3 cluster (MSP3/6/11) is the same CLASS but diverged long ago, and
    # measurement agreed -- all 20 anchored junctions were DBLMSP<->DBLMSP2 and none touched
    # MSP3/6/11, so they are deliberately left out. Also deliberately NOT the bare "merozoite
    # surface protein", which matches 15 genes and would swallow MSP1/2/4/5 on other contigs.
    # This pair produced the most recurrent de-novo everted "novel junction" in the 2,204-sample
    # cohort (21 samples, MAPQ 60) -- see the memory note: coverage proves it is NOT a duplication.
    r"duffy binding-like merozoite surface protein",
]

#: GFF gene-level feature types. GFF3 flavours differ: some write a plain `gene`, PlasmoDB/VEuPathDB
#: writes `protein_coding_gene` / `ncRNA_gene` / `pseudogene`. Matching only `gene` against a
#: VEuPathDB GFF silently yields ZERO paralogs and a blacklist missing 628 genes -- which is exactly
#: what a rebuild would have produced before this was widened. See the sanity guard in main().
GENE_FEATURES = {"gene", "protein_coding_gene", "ncRNA_gene", "pseudogene"}

#: A rebuild finding fewer than this many paralogous genes almost certainly means the GFF's feature
#: types or description field do not match, not that the genome has no paralogs. Fail loudly.
MIN_EXPECTED_PARALOGS = 100
PARA_RE = re.compile("|".join(PARALOG_PATTERNS), re.IGNORECASE)


def merge(iv):
    """Merge a list of [start, end] (1-based inclusive)."""
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def merge_within(iv, gap):
    """Merge intervals separated by at most ``gap`` bp, closing the intergenic space between
    adjacent members of a variant-antigen cluster (see --paralog-gap-fill)."""
    iv = sorted(iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + gap + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def load_bed3(path):  # BED 0-based half-open -> per-chrom [start1, end1] (1-based inclusive)
    d = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            d.setdefault(f[0], []).append([int(f[1]) + 1, int(f[2])])
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tandem", required=True, help="committed tandem_repeats.bed (BED3)")
    ap.add_argument("--gff", required=True, help="GFF3 for paralogous-gene detection")
    ap.add_argument("--paralog-out", required=True, help="output paralog_genes.bed")
    ap.add_argument("--blacklist-out", required=True, help="output het_artifact_blacklist.bed")
    ap.add_argument("--paralog-gap-fill", type=int, default=3000,
                    help="join two paralogous genes separated by at most this many bp, masking the "
                         "intergenic space INSIDE a variant-antigen cluster (default 3000; 0 to "
                         "disable). Measured motive: at Pf3D7_04_v3:157.3-158.3 kb, 32/32 surviving "
                         "false-het sites sat in the 2.3 kb gap BETWEEN a masked rifin pseudogene "
                         "and a masked stevor -- every gene body was already excluded. Padding "
                         "every gene instead would mask far more of the genome for no gain.")
    args = ap.parse_args()

    # 1) paralogous genes from the GFF -> paralog_genes.bed (whole genome, auditable)
    P = {}
    n_para = 0
    with open(args.paralog_out, "w") as fo:
        fo.write("# paralogous / multigene-family genes to exclude from het calling (BED, "
                 "0-based half-open). name = gene_id|description.\n")
        fo.write("# Generated by bin/build_het_blacklist.py from the GFF via PARALOG_PATTERNS: "
                 + ", ".join(PARALOG_PATTERNS) + "\n")
        rows = []
        with open(args.gff) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] not in GENE_FEATURES:
                    continue
                desc = f[8].replace("+", " ").replace("%2C", ",")
                if not PARA_RE.search(desc):
                    continue
                gid = ""
                m = re.search(r"ID=([^;]+)", f[8])
                if m:
                    gid = m.group(1)
                m = re.search(r"description=([^;]+)", desc)
                dtext = m.group(1) if m else ""
                rows.append((f[0], int(f[3]), int(f[4]), f"{gid}|{dtext}"))
                P.setdefault(f[0], []).append([int(f[3]), int(f[4])])
                n_para += 1
        for c, s1, e1, name in sorted(rows, key=lambda r: (r[0], r[1])):
            fo.write(f"{c}\t{s1 - 1}\t{e1}\t{name}\n")
    if n_para < MIN_EXPECTED_PARALOGS:
        raise SystemExit(
            f"build_het_blacklist: only {n_para} paralogous gene(s) matched in {args.gff} -- "
            f"expected at least {MIN_EXPECTED_PARALOGS}. The GFF's gene feature types "
            f"({', '.join(sorted(GENE_FEATURES))}) or its description= field probably do not "
            "match. Refusing to write a silently-empty blacklist.")
    P = {c: merge(v) for c, v in P.items()}
    if args.paralog_gap_fill > 0:
        P = {c: merge_within(v, args.paralog_gap_fill) for c, v in P.items()}

    # 2) blacklist = merge(tandem UNION paralog genes), whole genome
    T = {c: merge(v) for c, v in load_bed3(args.tandem).items()}
    chroms = sorted(set(T) | set(P))
    total = intervals = 0
    with open(args.blacklist_out, "w") as fo:
        fo.write("# het-artifact blacklist = tandem repeats UNION paralogous genes (whole genome, "
                 "BED 0-based half-open). Generated by bin/build_het_blacklist.py -- do not edit by "
                 "hand; edit tandem_repeats.bed / paralog_genes.bed and regenerate.\n")
        fo.write(f"# paralog genes matched: {n_para}; --paralog-gap-fill {args.paralog_gap_fill} "
                 f"(adjacent paralogous genes closer than this have the intergenic space between "
                 f"them masked too)\n")
        for c in chroms:
            for s, e in merge(T.get(c, []) + P.get(c, [])):
                fo.write(f"{c}\t{s - 1}\t{e}\n")
                total += e - (s - 1)
                intervals += 1
    print(f"paralog genes: {n_para} -> {args.paralog_out}")
    print(f"blacklist: {intervals} intervals, {total} bp -> {args.blacklist_out}")


if __name__ == "__main__":
    main()
