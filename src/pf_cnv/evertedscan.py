"""De-novo everted-pair (tandem-junction) discovery over coverage-discovered blocks.

Where ``faceaway`` TESTS a fixed catalogue of curated breakpoints, this SEARCHES: it takes the
blocks the coverage lines already found (covscan discovery / covscan / naivecov / gCNV block BEDs,
all of which share one name schema) and asks whether a tandem junction sits inside them, by
clustering everted read pairs on BOTH anchors at once.

Why this exists, measured on the 94-sample mixed cohort (see the faceaway audit):

* Scored against gCNV copy number, the catalogue-based faceaway test reaches **41.7% recall**.
  Of the 14 missed carriers, **8 have zero everted evidence at any catalogued breakpoint** -- the
  junction is simply not in the 47-row catalogue. No threshold can recover those.
* Only **11.7%** of unique everted pairs in that cohort land in a catalogued end window.
* `FCR3-UCSF` is the proof case: zero evidence at every catalogued MDR1 breakpoint, yet its real
  junction clusters cleanly at ``Pf3D7_05_v3:946,600 -> 976,000`` with 124 unique pairs.

BUT -- and this bounds the claim -- when scored the same way, de-novo discovery ALONE reaches only
16.7% recall at 33% precision, well BELOW the catalogue. Of the 14 carriers the catalogue misses it
recovers just 2 (FCR3-UCSF MDR1, Pf7G8 GCH1); for most of the rest (PfDd2/PfHB3/W2/D10 GCH1, the
PG039x MDR1 series) it finds nothing either, which means those junctions are invisible to everted
pairs altogether rather than merely uncatalogued. This is a DISCOVERY AID -- it localises a real
junction to ~20 bp and rediscovers known ones to within 20 bp of their catalogued coordinates --
not a detector.

**So it is published as a REPORT, never a call.** The table lands in ``<outdir>/everted/`` and is
not wired into integrate (same standalone treatment as Delly). Every row carries the evidence it
was found on -- ``n_pairs``, ``span``, both anchor spreads, ``median_mapq``, and
``block_everted_total`` / ``frac_block_everted`` (how big the everted pool in that block was, and
what share this cluster is) -- so a reader can weigh it without rerunning anything. Each row is
also annotated against the curated catalogue (``known_breakpoint`` / ``novelty``) within
``--known-tol``, because the useful question is which boundaries are NEW. Intended use is
intersection with covscan's de-novo findings and follow-up on anything that survives; there is no
solid truth set for novel boundaries, so nothing here should be treated as a confirmed event.

A real tandem junction gives a **tight, reciprocal** cluster: the reverse reads pile just right of
the left breakpoint and their forward mates just left of the right breakpoint, with an apparent
insert equal to the amplicon size. sWGA/phi29 chimeras and repeat mismapping give a smeared,
non-reciprocal, low-MAPQ cloud -- which is why anchor tightness, not raw count, is the filter.

sWGA GATING (project directive). Everted background is 2.4x higher on sWGA-like libraries
(0.935% of clean reads vs 0.386%) and the numerator carries 1.33x coordinate-duplicate inflation
vs 1.14x, so de-novo search there is dominated by false junctions. Rather than a bespoke
classifier, this reads covscan's existing per-sample ``coverage_class``: candidates from a
``swga_like`` sample are still REPORTED (so nothing is hidden) but carry ``discovery_call=0`` and
``status=swga_suppressed``, the same standalone-line treatment Delly gets.
"""

from __future__ import annotations

import argparse
import bisect
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from statistics import median

import pysam

from .breakpoints import read_tandem
from .hetblock import Blacklist, in_blacklist, load_blacklist


@dataclass
class Pair:
    """One coordinate-unique everted pair: reverse read at ``left``, forward mate at ``right``."""

    left: int
    right: int
    mapq: int

    @property
    def span(self) -> int:
        return self.right - self.left


@dataclass
class Junction:
    sample: str
    chrom: str
    block_start: int
    block_end: int
    block_source: str
    left_start: int
    left_end: int
    right_start: int
    right_end: int
    n_pairs: int
    span: int
    left_spread: int
    right_spread: int
    median_mapq: float
    # how much was LOOKED AT to find it, so a reader can weigh the evidence without rerunning:
    block_everted_total: int = 0      # every everted pair harvested in this block
    frac_block_everted: float = 0.0   # this cluster's share of that pool
    # Direction of the COVERAGE block this junction sits in. A real tandem duplication MUST
    # elevate coverage, so `del` (or nothing) beside an everted cluster is the mismapping
    # signature -- this is what unmasked the DBLMSP<->DBLMSP2 case, where 21/21 carriers had a
    # covscan de-novo DELETION and no dup anywhere in 2,204 samples despite MAPQ 60 throughout.
    coverage_direction: str = ""      # dup | del | del,dup | "" (no directional block)
    known_breakpoint: str = ""        # catalogued breakpoint id matched within --known-tol
    novelty: str = "novel"            # known | novel
    anchor_context: str = "unknown"   # same_gene | same_paralog_family | cross_gene | intergenic
    status: str = "candidate"
    reasons: list[str] = field(default_factory=list)


def _clean_everted(x, min_mapq: int) -> bool:
    """MalariaGEN's orientation predicate plus every filter the production counter lacks.

    ``bin/breakpoint_explore.py`` already applied these; the shipped ``faceaway`` counter does
    not, which is how a mate on another contig could be counted as junction support.
    """
    if (x.is_unmapped or x.is_secondary or x.is_supplementary or x.is_duplicate
            or x.is_qcfail):
        return False
    if not x.is_paired or x.mate_is_unmapped:
        return False
    if x.next_reference_id != x.reference_id:      # mate on another contig is not this junction
        return False
    if x.mapping_quality < min_mapq:
        return False
    return x.is_reverse and (not x.mate_is_reverse) and x.pos < x.mpos


def harvest(af, chrom: str, lo: int, hi: int, min_mapq: int) -> list[Pair]:
    """Coordinate-unique everted pairs whose reverse read falls in [lo, hi)."""
    seen: set[tuple[int, int]] = set()
    out: list[Pair] = []
    for x in af.fetch(chrom, max(0, lo), hi):
        if not _clean_everted(x, min_mapq):
            continue
        key = (x.pos, x.mpos)
        if key in seen:                            # PCR/optical duplicate by coordinate --
            continue                               # these BAMs are often not markdup'd
        seen.add(key)
        out.append(Pair(x.pos, x.mpos, x.mapping_quality))
    return out


def cluster(pairs: list[Pair], tol: int) -> list[list[Pair]]:
    """Single-linkage on BOTH anchors: a new pair joins a cluster only if it is within ``tol``
    of that cluster on the left AND on the right.

    Clustering on the left anchor alone is what makes a smeared chimera look like a junction --
    the whole point of the reciprocity requirement is that both ends must agree.

    Implementation note: pairs are swept in left order and a cluster is RETIRED once its newest
    left anchor falls more than ``tol`` behind, so only genuinely reachable clusters are compared
    against, and each cluster's right anchors are kept sorted for a bisect lookup. The obvious
    nested-loop version is O(n * clusters) and on a deep sWGA sample -- thousands of everted pairs
    forming thousands of singleton clusters -- that is quadratic: it took 40 s/sample where this
    takes well under one.
    """
    clusters: list[list[Pair]] = []
    active: list[tuple[list[Pair], list[int]]] = []   # (cluster, sorted right anchors)
    for p in sorted(pairs, key=lambda q: (q.left, q.right)):
        still: list[tuple[list[Pair], list[int]]] = []
        placed = False
        for c, rights in active:
            if p.left - c[-1].left > tol:             # left-sorted: unreachable from here on
                continue
            still.append((c, rights))
            if placed:
                continue
            i = bisect.bisect_left(rights, p.right)
            near = min((abs(rights[j] - p.right) for j in (i - 1, i) if 0 <= j < len(rights)),
                       default=tol + 1)
            if near <= tol:
                c.append(p)
                bisect.insort(rights, p.right)
                placed = True
        if not placed:
            c = [p]
            clusters.append(c)
            still.append((c, [p.right]))
        active = still
    return clusters


def call_junctions(
    pairs: list[Pair],
    *,
    sample: str,
    chrom: str,
    block: tuple[int, int],
    block_source: str,
    block_kind: str = "",
    blacklist: Blacklist,
    min_pairs: int,
    min_span: int,
    anchor_tol: int,
    max_spread: int,
    known: list[tuple] | None = None,
    known_tol: int = 3000,
    families: dict | None = None,
    family_win: int = 3000,
    genes: dict | None = None,
    anchor_win: int = 2000,
) -> list[Junction]:
    """Turn clustered everted pairs into junction candidates, with the reasons for any rejection."""
    out: list[Junction] = []
    for c in cluster(pairs, anchor_tol):
        lefts = [p.left for p in c]
        rights = [p.right for p in c]
        span = int(median(rights) - median(lefts))
        j = Junction(
            sample=sample, chrom=chrom, block_start=block[0], block_end=block[1],
            block_source=block_source,
            left_start=min(lefts), left_end=max(lefts),
            right_start=min(rights), right_end=max(rights),
            n_pairs=len(c), span=span,
            left_spread=max(lefts) - min(lefts), right_spread=max(rights) - min(rights),
            median_mapq=float(median([p.mapq for p in c])),
            coverage_direction=block_kind,
            block_everted_total=len(pairs),
            frac_block_everted=(len(c) / len(pairs)) if pairs else 0.0,
        )
        j.known_breakpoint = match_known(j, known or [], known_tol)
        j.novelty = "known" if j.known_breakpoint else "novel"
        j.anchor_context = anchor_context(j, genes or {}, families or {}, anchor_win)
        if j.n_pairs < min_pairs:
            j.status, _ = "rejected", j.reasons.append(f"n_pairs<{min_pairs}")
        # The dominant everted background is SHORT-RANGE: 18,264 of 28,670 pairs in the audit
        # cohort had an apparent insert under 1 kb. A junction shorter than the library's own
        # fragments is not resolvable from it.
        if j.span < min_span:
            j.status, _ = "rejected", j.reasons.append(f"span<{min_span}")
        if j.left_spread > max_spread or j.right_spread > max_spread:
            j.status, _ = "rejected", j.reasons.append("anchors_not_tight")
        if (in_blacklist(blacklist, chrom, j.left_start + 1)
                or in_blacklist(blacklist, chrom, j.right_end)):
            j.status, _ = "rejected", j.reasons.append("blacklisted_anchor")
        shared = same_paralog_family(j, families or {}, family_win)
        if shared:
            j.status = "rejected"
            j.reasons.append(f"same_paralog_family={shared}")
        out.append(j)
    return out


def _family_key(description: str) -> str:
    """Canonical paralogous-family label from a gene description.

    Derived from the description itself rather than a pattern list, so it cannot drift out of
    sync with `bin/build_het_blacklist.py`: `rifin` and `rifin, pseudogene` collapse to one
    family, as do every `erythrocyte membrane protein 1, PfEMP1` (var) and every
    `Plasmodium RNA of unknown function RUF6`.
    """
    d = description.lower().replace(", pseudogene", "").replace(" pseudogene", "")
    return re.sub(r"[^a-z0-9 ]", "", d).strip()


def load_paralog_families(bed_fn: str | None) -> dict[str, list[tuple[int, int, str]]]:
    """assets/paralog_genes.bed -> {chrom: [(start, end, family_key)]}. Name is `gene_id|desc`."""
    out: dict[str, list[tuple[int, int, str]]] = {}
    if not bed_fn or not Path(bed_fn).exists():
        return out
    with open(bed_fn) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            desc = f[3].split("|", 1)[1] if "|" in f[3] else ""
            out.setdefault(f[0], []).append((int(f[1]), int(f[2]), _family_key(desc)))
    return out


def same_paralog_family(j: "Junction", fams: dict, win: int) -> str:
    """Family shared by BOTH anchors, else '' -- the collapsed-paralog signature.

    Reads mismapping between two members of one multigene family produce a textbook everted
    cluster that is reciprocal, tight and high-count, so no amount of count/tightness filtering
    separates it from a real junction. What DOES separate it: a real tandem duplication joins two
    ARBITRARY points, while paralog mismapping joins family member to family member.

    Measured on the 94-sample cohort: EVERY novel discovery_call=1 junction (10/10) sat in
    chr07:521-577 kb with anchors on PfEMP1 <-> PfEMP1, rifin <-> rifin or RUF6 <-> RUF6. At
    win=3000 this rule removes 10/10 of them and keeps 11/11 junctions that match a curated
    boundary. Blacklist proximity does NOT work as a discriminator -- the real junctions sit
    CLOSER to blacklisted repeats (median 3 bp) than the artifacts do (median 111 bp), because
    real Pf amplicons arise by NAHR at repeats.
    """
    if not fams:
        return ""
    ivs = fams.get(j.chrom, [])
    left = {k for s, e, k in ivs if s - win <= j.left_start <= e + win}
    right = {k for s, e, k in ivs if s - win <= j.right_end <= e + win}
    shared = left & right
    return sorted(shared)[0] if shared else ""


#: GFF3 gene-level feature types. VEuPathDB writes protein_coding_gene / ncRNA_gene / pseudogene
#: rather than a plain `gene`; matching only `gene` silently annotates nothing.
GENE_FEATURES = {"gene", "protein_coding_gene", "ncRNA_gene", "pseudogene"}


def load_genes(gff_fn: str | None) -> dict[str, list[tuple[int, int, str, str]]]:
    """GFF3 -> {chrom: [(start, end, gene_id, family_key)]}, for the anchor_context annotation."""
    out: dict[str, list[tuple[int, int, str, str]]] = {}
    if not gff_fn or not Path(gff_fn).exists():
        return out
    import urllib.parse
    with open(gff_fn) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in GENE_FEATURES:
                continue
            at = {}
            for kv in f[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    at[k] = urllib.parse.unquote(v)
            out.setdefault(f[0], []).append(
                (int(f[3]), int(f[4]), at.get("ID", ""), _family_key(at.get("description", ""))))
    return out


def anchor_context(j: "Junction", genes: dict, fams: dict, win: int) -> str:
    """What the two anchors sit on -- an ANNOTATION, never a filter.

    Deliberately not a rejection rule. Measured on the 2,204-sample cohort, 102 of 171 novel
    junctions had both anchors in one gene -- but rejecting those would delete the SHORT-dup class
    outright: 5 junctions matching the curated `PfGCH1_promoter_dup_1` (spans 1.3-2.4 kb) are
    same-gene by construction, because a duplication shorter than a gene cannot be anything else.
    So the column lets a reader filter on it while nothing is hidden.

    Values: ``same_gene`` (intragenic repeat is the usual explanation),
    ``same_paralog_family``, ``cross_gene``, ``intergenic``, ``unknown`` (no --genes supplied).
    """
    shared_fam = same_paralog_family(j, fams, win)
    if shared_fam:
        return "same_paralog_family"
    ivs = genes.get(j.chrom, [])
    if not genes:
        return "unknown"
    left = {(g[2], g[3]) for g in ivs if g[0] - win <= j.left_start <= g[1] + win}
    right = {(g[2], g[3]) for g in ivs if g[0] - win <= j.right_end <= g[1] + win}
    if {g for g, _ in left} & {g for g, _ in right}:
        return "same_gene"
    lf = {f for _, f in left if f}
    rf = {f for _, f in right if f}
    if lf & rf:
        return "same_paralog_family"
    if not left and not right:
        return "intergenic"
    return "cross_gene"


def coverage_class_for(covscan_samples: str | None, sample: str) -> str:
    """Back-compat shim: just the gating label. See :func:`sample_qc_for`."""
    return sample_qc_for(covscan_samples, sample)["coverage_class"]


def load_known_boundaries(tandem_fn: str | None) -> list[tuple]:
    """Catalogued tandem boundaries as (chrom, left_lo, left_hi, right_lo, right_hi, id).

    ALL rows are loaded, including ``use=0``: the question a discovery table has to answer is
    "is this boundary already known", which a row being switched off for calling does not change.
    """
    if not tandem_fn or not Path(tandem_fn).exists():
        return []
    out = []
    for r in read_tandem(tandem_fn):
        out.append((r["chrom"], r["first_breakpoint_start"], r["first_breakpoint_end"],
                    r["second_breakpoint_start"], r["second_breakpoint_end"],
                    str(r["breakpoint_id"])))
    return out


def match_known(j: "Junction", known: list[tuple], tol: int) -> str:
    """Catalogued breakpoint id whose BOTH boundaries sit within ``tol`` of this junction, else ''.

    Both ends must match: a junction sharing only its left breakpoint with a catalogued row is a
    different event (several MDR1 rows share a left boundary and differ by 20 kb on the right).
    """
    def near(a_lo, a_hi, b_lo, b_hi):
        return max(a_lo, b_lo) - min(a_hi, b_hi) <= tol

    for chrom, l_lo, l_hi, r_lo, r_hi, bid in known:
        if chrom != j.chrom:
            continue
        if near(j.left_start, j.left_end, l_lo, l_hi) and near(j.right_start, j.right_end, r_lo, r_hi):
            return bid
    return ""


def read_blocks(paths: list[str], sample: str, pad: int) -> list[tuple[str, int, int, str]]:
    """Blocks belonging to ``sample`` from any of the shared-schema block BEDs.

    Name column is ``sample|gene|type|...`` across every block track, so one reader serves them
    all. Overlapping/adjacent blocks are merged so a junction is not reported once per track.
    """
    raw: dict[str, list[tuple[int, int, str]]] = {}
    for path in paths:
        src = Path(path).stem
        with open(path) as fh:
            for line in fh:
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 4 or f[3].split("|", 1)[0] != sample:
                    continue
                parts = f[3].split("|")
                kind = parts[2] if len(parts) > 2 else ""
                raw.setdefault(f[0], []).append(
                    (max(0, int(f[1]) - pad), int(f[2]) + pad, src, kind))
    out: list[tuple[str, int, int, str, str]] = []
    for chrom, ivs in raw.items():
        ivs.sort()
        cur_s, cur_e, srcs, kinds = ivs[0][0], ivs[0][1], {ivs[0][2]}, {ivs[0][3]}
        for s, e, src, kind in ivs[1:]:
            if s <= cur_e:
                cur_e = max(cur_e, e)
                srcs.add(src)
                kinds.add(kind)
            else:
                out.append((chrom, cur_s, cur_e, ",".join(sorted(srcs)),
                            ",".join(sorted(k for k in kinds if k))))
                cur_s, cur_e, srcs, kinds = s, e, {src}, {kind}
        out.append((chrom, cur_s, cur_e, ",".join(sorted(srcs)),
                    ",".join(sorted(k for k in kinds if k))))
    return out


def sample_qc_for(covscan_samples: str | None, sample: str) -> dict:
    """Per-sample covscan QC: ``coverage_class`` (uniform | swga_like), ``covscan_qc``, ``dispersion``.

    ``coverage_class`` gates calling and was validated on the 94-BAM cohort against an independent
    depth-CV classification: 53/53 standard WGS labelled ``uniform`` (no false swga_like), 37/41
    sWGA-like labelled ``swga_like``. 'unknown' (covscan not run) stays callable -- silently
    suppressing everything would be worse.

    ``covscan_qc``/``dispersion`` are carried as ANNOTATION because coverage_class alone has a
    blind spot: **hybrid-capture libraries read as `uniform`**. In the 2,204-sample cohort the four
    `OHP*` capture samples were all `uniform` yet all `covscan_qc=noisy` with dispersion ~0.79
    against a cohort median of 0.159, and they produced **24.2 novel junctions per sample against
    0.027 for ordinary samples -- a ~900x enrichment**. Emitting these two columns makes that
    self-evident in the table instead of requiring a cross-reference.
    """
    out = {"coverage_class": "unknown", "covscan_qc": "", "dispersion": ""}
    if not covscan_samples:
        return out
    p = Path(covscan_samples)
    if not p.exists():
        return out
    import csv
    with p.open(newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("sample") == sample:
                out["coverage_class"] = r.get("coverage_class") or "unknown"
                out["covscan_qc"] = r.get("covscan_qc", "") or ""
                out["dispersion"] = r.get("dispersion", "") or ""
                break
    return out


_COLS = ["sample", "coverage_class", "chrom", "block_start", "block_end", "block_source",
         "left_start", "left_end", "right_start", "right_end", "n_pairs", "span",
         "left_spread", "right_spread", "median_mapq",
         "block_everted_total", "frac_block_everted", "known_breakpoint", "novelty",
         "anchor_context", "coverage_direction", "n_novel_in_sample", "covscan_qc", "dispersion",
         "discovery_call", "status", "reason"]


def write_tsv(junctions: list[Junction], out_fn: str | Path, coverage_class: str,
              emit_rejected: bool = False, qc: dict | None = None) -> int:
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    # how many NOVEL junctions this sample contributes -- two samples produced 89 of the 171 in
    # the 2,204-sample cohort, so a per-sample count makes that visible without suppressing it
    n_novel = sum(1 for j in junctions
                  if j.status != "rejected" and j.novelty == "novel")
    n_called = 0
    with out_fn.open("w") as fo:
        fo.write("\t".join(_COLS) + "\n")
        for j in sorted(junctions, key=lambda x: (x.chrom, x.left_start)):
            if j.status == "rejected" and not emit_rejected:
                continue          # structural failures are noise in a discovery table
            status, reasons = j.status, list(j.reasons)
            call = 1 if status == "candidate" else 0
            # sWGA: report, do not call (project directive; same standalone treatment as Delly)
            if call and coverage_class == "swga_like":
                call, status = 0, "swga_suppressed"
                reasons.append("coverage_class=swga_like")
            n_called += call
            fo.write("\t".join(str(v) for v in [
                j.sample, coverage_class, j.chrom, j.block_start, j.block_end, j.block_source,
                j.left_start, j.left_end, j.right_start, j.right_end, j.n_pairs, j.span,
                j.left_spread, j.right_spread, f"{j.median_mapq:.1f}",
                j.block_everted_total, f"{j.frac_block_everted:.4f}",
                j.known_breakpoint, j.novelty, j.anchor_context, j.coverage_direction, n_novel,
                (qc or {}).get("covscan_qc", ""), (qc or {}).get("dispersion", ""),
                call, status,
                "; ".join(reasons),
            ]) + "\n")
    return n_called


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True, help="indexed BAM")
    p.add_argument("--blocks", required=True, nargs="+",
                   help="one or more shared-schema block BEDs (covscan discovery, covscan, "
                        "naivecov, gcnv); rows are filtered to --sample and merged")
    p.add_argument("--out", required=True)
    p.add_argument("--blacklist", help="BED of artifact regions (het_artifact_blacklist.bed): a "
                                       "candidate whose anchor lands in one is rejected")
    p.add_argument("--covscan-samples", help="covscan_samples.tsv, for per-sample coverage_class")
    p.add_argument("--min-mapq", type=int, default=20,
                   help="MAPQ floor (default 20 -- what separated real junctions from the "
                        "MAPQ~48 phi29 chimera in this project)")
    p.add_argument("--genes", help="GFF3 of gene features -- populates the `anchor_context` "
                                   "ANNOTATION column (same_gene / same_paralog_family / "
                                   "cross_gene / intergenic). Purely informational: it never "
                                   "rejects a junction, because a duplication SHORTER than a gene "
                                   "is same-gene by construction and filtering on it would delete "
                                   "the short-dup class (5 curated PfGCH1_promoter_dup_1 matches "
                                   "in the 2,204-sample cohort are same_gene).")
    p.add_argument("--anchor-win", type=int, default=2000,
                   help="how near a gene an anchor must fall to be annotated with it")
    p.add_argument("--paralog-genes",
                   help="assets/paralog_genes.bed -- reject a junction whose two anchors sit in "
                        "the SAME multigene family (PfEMP1<->PfEMP1 etc). This is the only filter "
                        "that separates collapsed-paralog mismapping from a real junction; "
                        "blacklist proximity does not, because real Pf amplicons arise by NAHR "
                        "at repeats and sit CLOSER to them than the artifacts do.")
    p.add_argument("--paralog-family-win", type=int, default=3000,
                   help="how near a family member an anchor must fall (default 3000)")
    p.add_argument("--tandem", help="breakpoints_tandem.onebased.tsv -- annotates each junction with the "
                                    "catalogued breakpoint it matches (within --known-tol), so a "
                                    "reader can tell a re-discovery from a genuinely new boundary")
    p.add_argument("--known-tol", type=int, default=3000,
                   help="a junction is 'known' when BOTH its boundaries fall within this of a "
                        "catalogued row (default 3000)")
    p.add_argument("--emit-rejected", action="store_true",
                   help="also write clusters that failed the structural filters (debugging)")
    p.add_argument("--min-pairs", type=int, default=20,
                   help="minimum unique everted pairs (default 20). This is an INCLUSION bar for "
                        "a discovery table, not a calling threshold -- nothing here feeds a call. "
                        "For reference, if it were used to CALL, the union with the curated "
                        "catalogue scored 50%% recall / 52%% precision at 5, 60%% at 20 and 80%% "
                        "at 80 on one 24-positive cohort.")
    p.add_argument("--min-span", type=int, default=1000,
                   help="reject junctions shorter than this (default 1000): short-range everted "
                        "background dominates the raw pool")
    p.add_argument("--anchor-tol", type=int, default=500,
                   help="two pairs join a cluster only if within this on BOTH anchors")
    p.add_argument("--max-spread", type=int, default=2000,
                   help="reject a cluster whose anchors span more than this -- a smeared cloud "
                        "is a chimera, not a junction")
    p.add_argument("--pad", type=int, default=5000, help="bp added each side of a block")
    args = p.parse_args(argv)

    qc = sample_qc_for(args.covscan_samples, args.sample)
    cls = qc["coverage_class"]
    known = load_known_boundaries(args.tandem)
    families = load_paralog_families(args.paralog_genes)
    gene_ivs = load_genes(args.genes)
    blocks = read_blocks(args.blocks, args.sample, args.pad)
    bl = load_blacklist(args.blacklist) if args.blacklist else {}

    junctions: list[Junction] = []
    with pysam.AlignmentFile(args.bam, "rb") as af:
        refs = set(af.references)
        for chrom, lo, hi, src, kind in blocks:
            if chrom not in refs:
                continue
            pairs = harvest(af, chrom, lo, hi, args.min_mapq)
            junctions += call_junctions(
                pairs, sample=args.sample, chrom=chrom, block=(lo, hi), block_source=src,
                block_kind=kind,
                blacklist=bl, min_pairs=args.min_pairs, min_span=args.min_span,
                anchor_tol=args.anchor_tol, max_spread=args.max_spread,
                known=known, known_tol=args.known_tol,
                families=families, family_win=args.paralog_family_win,
                genes=gene_ivs, anchor_win=args.anchor_win)

    n_called = write_tsv(junctions, args.out, cls, emit_rejected=args.emit_rejected, qc=qc)
    kept = [j for j in junctions if j.status != "rejected"]
    n_known = sum(1 for j in kept if j.novelty == "known")
    print(f"evertedscan: {args.sample} [{cls}] {len(blocks)} block(s) -> {len(junctions)} "
          f"cluster(s), {len(kept)} reported ({n_known} matching a known boundary), "
          f"{n_called} flagged discovery_call=1 -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
