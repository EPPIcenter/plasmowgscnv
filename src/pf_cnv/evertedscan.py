"""De-novo everted-pair (tandem-junction) discovery over coverage-discovered blocks.

``faceaway`` tests a fixed catalogue of curated breakpoints; this searches. It takes the blocks the
coverage lines found (covscan discovery, covscan, naivecov and gCNV block BEDs, which share one name
schema) and looks for a tandem junction inside them by clustering everted read pairs on both anchors
at once.

A real tandem junction gives a tight, reciprocal cluster: the reverse reads pile up just right of the
left breakpoint and their forward mates just left of the right breakpoint, with an apparent insert
equal to the amplicon size. sWGA chimeras and repeat mismapping give a smeared, non-reciprocal cloud,
so anchor tightness is a filter alongside the pair count.

The table is a report, not a call: integrate does not read it. Not every duplication produces everted
pairs, so an empty table is not evidence of absence. Each row carries the evidence behind it
(``n_pairs``, ``span``, anchor spreads, ``median_mapq``, and the cluster's share of the block's
everted pairs) and is annotated against the curated catalogue (``known_breakpoint`` / ``novelty``,
within ``--known-tol``).

sWGA libraries have a high everted background, so candidates from a sample whose covscan
``coverage_class`` is ``swga_like`` are reported with ``discovery_call=0`` and
``status=swga_suppressed``.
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
    # size of the pool this cluster was drawn from
    block_everted_total: int = 0      # every everted pair harvested in this block
    frac_block_everted: float = 0.0   # this cluster's share of that pool
    # Direction of the coverage block the junction sits in. A real tandem duplication raises
    # coverage, so `del` or no direction beside an everted cluster suggests mismapping.
    coverage_direction: str = ""      # dup | del | del,dup | "" (no directional block)
    known_breakpoint: str = ""        # catalogued breakpoint id matched within --known-tol
    novelty: str = "novel"            # known | novel
    anchor_context: str = "unknown"   # same_gene | same_paralog_family | cross_gene | intergenic
    status: str = "candidate"
    reasons: list[str] = field(default_factory=list)


def _clean_everted(x, min_mapq: int) -> bool:
    """Everted orientation (as in ``faceaway``) plus read-quality and same-contig filters."""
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
        if key in seen:                            # duplicate by coordinate; the BAM may not
            continue                               # have been duplicate-marked
        seen.add(key)
        out.append(Pair(x.pos, x.mpos, x.mapping_quality))
    return out


def cluster(pairs: list[Pair], tol: int) -> list[list[Pair]]:
    """Single-linkage on both anchors: a pair joins a cluster only if it is within ``tol`` on the
    left and on the right. Clustering on one anchor alone would merge a smeared chimera.

    Pairs are swept in left order and a cluster is retired once its newest left anchor falls more
    than ``tol`` behind. Right anchors are kept sorted for a bisect lookup. This avoids comparing
    every pair with every cluster, which is quadratic on samples with many singleton clusters.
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
        # Most everted background is short-range, and a junction shorter than the library's own
        # fragments cannot be resolved from it.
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

    Derived from the description itself, so it needs no pattern list: `rifin` and
    `rifin, pseudogene` collapse to one family, as do all `erythrocyte membrane protein 1, PfEMP1`
    (var) genes.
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
    """Family shared by both anchors, else ''.

    Reads mismapping between two members of a multigene family give a reciprocal, tight, high-count
    everted cluster that count and tightness filters cannot reject. A real tandem duplication joins
    two arbitrary points, whereas paralog mismapping joins one family member to another. Proximity
    to blacklisted repeats is not a usable test, because real amplicons often arise by recombination
    between repeats.
    """
    if not fams:
        return ""
    ivs = fams.get(j.chrom, [])
    left = {k for s, e, k in ivs if s - win <= j.left_start <= e + win}
    right = {k for s, e, k in ivs if s - win <= j.right_end <= e + win}
    shared = left & right
    return sorted(shared)[0] if shared else ""


#: GFF3 gene-level feature types. VEuPathDB writes protein_coding_gene / ncRNA_gene / pseudogene
#: rather than a plain `gene`.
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
    """What the two anchors sit on. This is an annotation, never a filter.

    A duplication shorter than a gene has both anchors in that gene, so rejecting ``same_gene``
    would remove real short duplications.

    Values: ``same_gene``, ``same_paralog_family``, ``cross_gene``, ``intergenic``, ``unknown``
    (no genes supplied).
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
    """Only the ``coverage_class`` field of :func:`sample_qc_for`."""
    return sample_qc_for(covscan_samples, sample)["coverage_class"]


def load_known_boundaries(tandem_fn: str | None) -> list[tuple]:
    """Catalogued tandem boundaries as (chrom, left_lo, left_hi, right_lo, right_hi, id).

    Rows with ``use=0`` are included: a boundary switched off for calling is still known.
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
    """Catalogued breakpoint id whose two boundaries both sit within ``tol`` of this junction, else ''.

    Both ends must match: curated rows can share a left boundary and differ on the right, so a
    one-sided match is a different event.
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

    The name column is ``sample|gene|type|...`` in every block track. Overlapping blocks are merged,
    so a junction is not reported once per track.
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

    ``coverage_class`` gates ``discovery_call``. 'unknown' (covscan not run) stays callable.

    ``covscan_qc`` and ``dispersion`` are annotation only. They cover what coverage_class misses:
    hybrid-capture libraries can read as ``uniform`` while being noisy, and can yield many false
    junctions.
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
    # novel junctions in this sample, repeated on each row: a high count marks a noisy library
    n_novel = sum(1 for j in junctions
                  if j.status != "rejected" and j.novelty == "novel")
    n_called = 0
    with out_fn.open("w") as fo:
        fo.write("\t".join(_COLS) + "\n")
        for j in sorted(junctions, key=lambda x: (x.chrom, x.left_start)):
            if j.status == "rejected" and not emit_rejected:
                continue
            status, reasons = j.status, list(j.reasons)
            call = 1 if status == "candidate" else 0
            # sWGA: report, do not call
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
                   help="MAPQ floor (default 20); lower values admit more mismapped and chimeric pairs")
    p.add_argument("--genes", help="GFF3 of gene features, used to fill the `anchor_context` "
                                   "annotation column (same_gene / same_paralog_family / "
                                   "cross_gene / intergenic). It never rejects a junction, because "
                                   "a duplication shorter than a gene is same_gene by definition.")
    p.add_argument("--anchor-win", type=int, default=2000,
                   help="how near a gene an anchor must fall to be annotated with it")
    p.add_argument("--paralog-genes",
                   help="assets/paralog_genes.bed: reject a junction whose two anchors sit in the "
                        "same multigene family (e.g. PfEMP1 to PfEMP1), the signature of reads "
                        "mismapping between paralogs")
    p.add_argument("--paralog-family-win", type=int, default=3000,
                   help="how near a family member an anchor must fall (default 3000)")
    p.add_argument("--tandem", help="breakpoints_tandem.onebased.tsv: annotates each junction with "
                                    "the catalogued breakpoint it matches, within --known-tol")
    p.add_argument("--known-tol", type=int, default=3000,
                   help="a junction is 'known' when both its boundaries fall within this of a "
                        "catalogued row (default 3000)")
    p.add_argument("--emit-rejected", action="store_true",
                   help="also write clusters that failed the structural filters (debugging)")
    p.add_argument("--min-pairs", type=int, default=20,
                   help="minimum unique everted pairs for a junction to be listed (default 20)")
    p.add_argument("--min-span", type=int, default=1000,
                   help="reject junctions shorter than this (default 1000), where short-range "
                        "everted background dominates")
    p.add_argument("--anchor-tol", type=int, default=500,
                   help="two pairs join a cluster only if within this on both anchors")
    p.add_argument("--max-spread", type=int, default=2000,
                   help="reject a cluster whose anchors span more than this; a smeared cluster "
                        "suggests a chimera")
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
