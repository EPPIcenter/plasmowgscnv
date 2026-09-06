"""Heterozygosity-block caller.

In a monoclonal haploid, a contiguous block of ~0.5-VAF SNPs is a duplication of divergent
copies. This signal is independent of coverage and of any SV caller, and is junction-agnostic
-- it finds novel duplication architectures that faceaway (fixed curated breakpoints) cannot.

Design:

* Trusted sites are OPTIONAL. If ``--trusted-sites`` is given (VCF or BED), VAF is computed only
  at those positions; otherwise biallelic SNPs are called de novo within the region.
* Whether de novo or trusted, every candidate is passed through a STRAND-BIAS artifact filter.
  A real het/CNV allele is strand-balanced; an Illumina sequence-specific error (SSE, Nakamura
  2011) is strand-restricted and lands at exactly the 0.25/0.33 VAF a 3-4 copy locus would show,
  so it must be excluded from VAF/CN estimation. See docs/strand_bias_artifact_exclusion.md.
* A position blacklist (assets/het_artifact_blacklist.bed) hard-excludes tandem-repeat and
  paralogous-gene loci where mismapping pileups fake a divergent-copy het block.

We report the median VAF of surviving het sites, but do NOT infer copy number from it. VAF->CN
is only well-defined for the simplest architectures (median ~0.50 could be 2 copies, or 4 copies
with one divergent, ...); with >2 copies or multiple distinct haplotypes the mapping is ambiguous
and a single median is misleading. Downstream callers get the median VAF and decide.

The het VAF window is symmetric about 0.5: a single ``vaf_low`` sets the window to
[vaf_low, 1 - vaf_low], so it cannot be configured lopsided.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from math import log, log10
from pathlib import Path

from pf_cnv import blockbed
from statistics import median

from scipy.stats import fisher_exact
from pf_cnv.coords import interval0, pos0


# --------------------------------------------------------------------------- #
# strand-bias artifact filter (docs/strand_bias_artifact_exclusion.md)
# --------------------------------------------------------------------------- #
def fisher_sb_phred(ref_fwd: int, alt_fwd: int, ref_rev: int, alt_rev: int) -> float:
    """Fisher-exact strand bias as a Phred score (-10 log10 p)."""
    p = fisher_exact([[ref_fwd, alt_fwd], [ref_rev, alt_rev]])[1]
    return -10.0 * log10(max(p, 1e-300))


def strand_odds_ratio(ref_fwd: int, alt_fwd: int, ref_rev: int, alt_rev: int) -> float:
    """GATK's StrandOddsRatio on the 2x2 ref/alt-by-strand table, with the +1 pseudocount.

    Why this and not the Fisher Phred above: SOR is an **effect size** -- scale every count by
    the same factor and it does not move -- whereas a Fisher p-value answers "am I sure there is
    a skew", a question whose answer is always yes once depth is high enough. In sWGA the
    per-site depth spans 20 to thousands WITHIN one sample, so a p-value threshold silently
    becomes a different filter in every window. Measured on this project: a fixed mild skew
    (per-strand VAF 0.40/0.25) scores Fisher Phred 4 at 50x and 290 at 5000x, crossing a
    Phred-60 cut at ~1000x, while its SOR is flat.
    """
    rf, af = ref_fwd + 1, alt_fwd + 1
    rr, ar = ref_rev + 1, alt_rev + 1
    r = (rf * ar) / (rr * af)
    symmetrical = r + 1.0 / r
    ref_ratio = min(rf, rr) / max(rf, rr)
    alt_ratio = min(af, ar) / max(af, ar)
    return log(symmetrical) + log(ref_ratio) - log(alt_ratio)


@dataclass
class SBVerdict:
    drop: bool
    vaf_fwd: float
    vaf_rev: float
    sb_phred: float
    sor: float = 0.0
    reasons: list[str] = field(default_factory=list)


def strand_bias_verdict(
    ref_fwd: int,
    alt_fwd: int,
    ref_rev: int,
    alt_rev: int,
    ratio_hard: float = 0.15,
    min_minor_depth: int = 20,
    sor_hard: float | None = 3.0,
    sb_hard: float | None = None,
) -> SBVerdict:
    """Drop a site if the alt is strand-restricted (with adequate minor-strand depth to have
    detected it) or shows extreme strand bias.

    Strand bias is tested as SOR (an effect size, ``sor_hard``, GATK's own cutoff of 3) rather
    than as a Fisher p-value. ``sb_hard`` re-enables the old Phred arm if set, but it is off by
    default: see :func:`strand_odds_ratio` for why a p-value cutoff is a depth-varying filter.
    The Phred value is still computed and reported either way."""
    dpf, dpr = ref_fwd + alt_fwd, ref_rev + alt_rev
    vaf_f = alt_fwd / dpf if dpf else 0.0
    vaf_r = alt_rev / dpr if dpr else 0.0
    minor, major = sorted((vaf_f, vaf_r))
    ratio = (minor / major) if major > 0 else 1.0
    sb = fisher_sb_phred(ref_fwd, alt_fwd, ref_rev, alt_rev)
    sor = strand_odds_ratio(ref_fwd, alt_fwd, ref_rev, alt_rev)
    minor_depth = dpf if vaf_f <= vaf_r else dpr

    drop, reasons = False, []
    if ratio < ratio_hard and minor_depth >= min_minor_depth:
        drop = True
        reasons.append(f"strand-restricted(ratio={ratio:.3f},minor_dp={minor_depth})")
    if sor_hard is not None and sor > sor_hard:
        drop = True
        reasons.append(f"SOR={sor:.2f}")
    if sb_hard is not None and sb > sb_hard:
        drop = True
        reasons.append(f"fisherSB={sb:.0f}")
    return SBVerdict(drop, vaf_f, vaf_r, sb, sor, reasons)


QC_TAGS = ("MQ", "MQBZ", "MQSBZ", "RPBZ", "SCBZ", "BQBZ", "MQ0F")

#: threshold name -> (INFO tag(s) it reads, comparison). Mirrors plasgenomicsutils'
#: `_bcftools_qc_expr` / `_BCFTOOLS_QC_NEEDS` so the two codebases ask the same questions of a
#: bcftools callset. The *BZ tags are tested on abs(): they are documented "closer to 0 is
#: better", and a read-position or mapping artifact leans either way.
QC_RULES = {
    "min_mq":     (("MQ",),            "lt"),   # site RMS mapping quality
    "max_bias_z": (("MQBZ", "MQSBZ"),  "abs"),  # alt reads mismapped, or MQ skewed by strand
    "read_pos_z": (("RPBZ", "SCBZ"),   "abs"),  # alt sits at read ends / in soft-clips
    "bqbz_z":     (("BQBZ",),          "abs"),  # alt base qualities skewed
    "max_mq0f":   (("MQ0F",),          "gt"),   # fraction of MQ0 reads
}


def qc_verdict(qc: dict, thresholds: dict) -> tuple[bool, list[str]]:
    """Drop verdict from the caller's own QC metrics. Returns (drop, reasons).

    An absent tag never drops a site. That is deliberate and is the trap plasgenomicsutils'
    call_variants documents: *"a comparison against a tag that is not there is simply false"*,
    so a filter applied to a callset lacking the tag silently passes everything. The static
    guard for that is in :func:`check_qc_available`; the runtime one is
    :func:`unpopulated_qc_tags`.
    """
    drop, reasons = False, []
    for name, (tags, how) in QC_RULES.items():
        thr = thresholds.get(name)
        if thr is None:
            continue
        for tag in tags:
            v = qc.get(tag)
            if v is None:
                continue
            if (how == "lt" and v < thr) or (how == "gt" and v > thr) or \
               (how == "abs" and abs(v) > thr):
                drop = True
                reasons.append(f"{tag}={v:.3g}")
    return drop, reasons


def check_qc_available(thresholds: dict, use_call: bool) -> None:
    """Refuse to run a QC threshold whose tag the chain cannot produce.

    `bcftools mpileup` alone writes only DP / I16 / QS / MQ0F to INFO -- MQ and every *BZ tag
    appear only after `bcftools call`. Without this guard those thresholds would be set, match
    nothing, and report a clean callset.
    """
    if use_call:
        return
    need = sorted({t for name, (tags, _) in QC_RULES.items()
                   if thresholds.get(name) is not None
                   for t in tags if t != "MQ0F"})   # MQ0F is the one mpileup does write
    if need:
        raise SystemExit(
            "hetblock: --no-call was given, but these QC thresholds read INFO tags that only "
            f"`bcftools call` produces: {', '.join(need)}. Either drop the thresholds or keep "
            "the call step (it is FASTER with --skip-indels, which hetblock uses by default).")


def unpopulated_qc_tags(sites: "list[Site]", thresholds: dict) -> list[str]:
    """Tags a threshold was set for but which no site in the region actually carried."""
    seen = {t for s in sites for t, v in s.qc.items() if v is not None}
    return sorted({t for name, (tags, _) in QC_RULES.items()
                   if thresholds.get(name) is not None
                   for t in tags if t not in seen})


# --------------------------------------------------------------------------- #
# blacklist
# --------------------------------------------------------------------------- #
Blacklist = "dict[str, tuple[list[int], list[int]]]"  # chrom -> (starts, ends), 1-based inclusive


def load_blacklist(bed_fn: str | Path | None) -> Blacklist:
    """Load a BED of artifact regions -> per-chrom merged intervals for O(log n) membership.

    Stored as {chrom: (starts, ends)} with parallel sorted lists (1-based inclusive), so a
    whole-genome blacklist costs a few tens of thousands of intervals rather than a position set
    with millions of entries. Membership: see ``in_blacklist``.
    """
    raw: dict[str, list[tuple[int, int]]] = {}
    if not bed_fn:
        return {}
    p = Path(bed_fn)
    if not p.exists():
        return {}
    with p.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith(("#", "track", "browser")):
                continue
            f = line.split("\t")
            chrom, start, end = f[0], int(f[1]), int(f[2])
            raw.setdefault(chrom, []).append((start + 1, end))  # BED 0-based half-open -> 1-based

    out: Blacklist = {}
    for chrom, ivs in raw.items():
        ivs.sort()
        merged: list[list[int]] = []
        for s, e in ivs:
            if merged and s <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        out[chrom] = ([s for s, _ in merged], [e for _, e in merged])
    return out


def in_blacklist(bl: Blacklist, chrom: str, pos1: int) -> bool:
    """True if 1-based ``pos1`` falls in any blacklist interval on ``chrom``."""
    hit = bl.get(chrom)
    if not hit:
        return False
    starts, ends = hit
    i = bisect.bisect_right(starts, pos1) - 1  # rightmost interval with start <= pos1
    return i >= 0 and pos1 <= ends[i]


# --------------------------------------------------------------------------- #
# per-site allele depths from bcftools
# --------------------------------------------------------------------------- #
@dataclass
class Site:
    chrom: str
    pos: int
    ref: str
    alt: str
    ref_fwd: int
    alt_fwd: int
    ref_rev: int
    alt_rev: int
    # bcftools' own per-site QC metrics (MQ, MQBZ, MQSBZ, RPBZ, SCBZ, BQBZ, MQ0F). Only
    # populated when the pileup is run through `bcftools call` -- mpileup alone writes none
    # of them. Missing/"." stays None, and a None is never a reason to drop (mirroring
    # bcftools' own `TAG!="."` guard: a comparison against an absent tag is simply false).
    qc: dict = field(default_factory=dict)

    @property
    def depth(self) -> int:
        return self.ref_fwd + self.alt_fwd + self.ref_rev + self.alt_rev

    @property
    def alt_depth(self) -> int:
        return self.alt_fwd + self.alt_rev

    @property
    def vaf(self) -> float:
        return self.alt_depth / self.depth if self.depth else 0.0


def _bcftools() -> str:
    exe = shutil.which("bcftools")
    if not exe:
        raise RuntimeError("bcftools not found on PATH (activate the pf_cnv conda env)")
    return exe


def iter_sites(
    bam: str,
    ref: str,
    region: str,
    trusted_sites: str | None,
    q: int,
    Q: int,
    max_depth: int,
    use_call: bool = True,
    skip_indels: bool = True,
) -> "list[Site]":
    """Run mpileup[|call]|norm|query and yield biallelic-SNP candidates with strand depths.

    ``use_call`` inserts ``bcftools call -m``, which is the ONLY way to obtain the per-site QC
    metrics (MQ, RPBZ, SCBZ, MQBZ, MQSBZ, BQBZ) that :func:`qc_verdict` reads -- ``mpileup``
    alone writes just DP / I16 / QS / MQ0F. ``skip_indels`` (``-I``) costs nothing because
    indels are discarded below anyway, and it more than pays for the call step: measured on a
    79 kb region, mpileup+call+`-I` ran in 0.46 s against 0.65 s for the old mpileup-only chain
    (PfDd2) and 0.96 s against 1.56 s (FCR3-UCSF).
    """
    bcf = _bcftools()
    # --ignore-RG: pile the WHOLE bam up as ONE sample. A merged/multi-@RG-SM bam (e.g. two ENA runs
    # of the same biological isolate) otherwise emits one FORMAT column PER sample, so the per-sample
    # `[%ADF]`/`[%ADR]` iteration concatenates their "ref,alt" strings with no separator
    # (e.g. "69,1" + "62,0" -> "69,162,0"); the downstream `.split(",")[:2]` then reads the second
    # sample's ref-forward as a bogus alt depth, faking a ~0.5-VAF het at every covered site across
    # the whole region. Treating the bam as a single sample restores the correct single "ref,alt".
    mpileup = [
        bcf, "mpileup", "--ignore-RG", "-B", "-d", str(max_depth), "-q", str(q), "-Q", str(Q),
        "-a", "FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/SP,FORMAT/DP",
        "-f", ref, "-r", region,
    ]
    if skip_indels:
        mpileup.append("-I")
    if trusted_sites:
        mpileup += ["-T", trusted_sites]
    mpileup += [bam, "-Ou"]

    # --ploidy 2 so `call` can express a het; hetblock never reads GT, but a haploid model
    # would collapse the very sites this tool exists to find.
    call = [bcf, "call", "-m", "--ploidy", "2", "-Ou"]
    norm = [bcf, "norm", "-m-", "-f", ref, "-Ou"]
    view = [bcf, "view", "-e", 'ALT="."', "-Ou"]
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t[%ADF]\t[%ADR]"
    if use_call:
        fmt += "".join(f"\t%INFO/{t}" for t in QC_TAGS)
    query = [bcf, "query", "-f", fmt + "\n"]

    stages = [mpileup] + ([call] if use_call else []) + [norm, view, query]
    procs = []
    prev = None
    for i, cmd in enumerate(stages):
        last = i == len(stages) - 1
        procs.append(subprocess.Popen(
            cmd,
            stdin=(prev.stdout if prev else None),
            stdout=subprocess.PIPE,
            stderr=(subprocess.PIPE if last else subprocess.DEVNULL),
            text=last,
        ))
        if prev:
            prev.stdout.close()
        prev = procs[-1]
    out, err = procs[-1].communicate()
    if procs[-1].returncode != 0:
        raise RuntimeError(f"bcftools pipeline failed: {err}")

    sites: list[Site] = []
    n_fixed = 6 + (len(QC_TAGS) if use_call else 0)
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < n_fixed:
            continue
        chrom, pos, ref_b, alt_b, adf, adr = f[:6]
        if alt_b in (".", "<*>") or len(ref_b) != 1 or len(alt_b) != 1:
            continue  # SNPs only
        if ref_b.upper() not in "ACGT" or alt_b.upper() not in "ACGT":
            continue
        try:
            rf, af = (int(x) for x in adf.split(",")[:2])
            rr, ar = (int(x) for x in adr.split(",")[:2])
        except (ValueError, IndexError):
            continue
        qc: dict = {}
        if use_call:
            for tag, raw in zip(QC_TAGS, f[6:6 + len(QC_TAGS)]):
                try:
                    qc[tag] = float(raw)
                except ValueError:
                    qc[tag] = None          # "." -- absent, never a reason to drop
        sites.append(Site(chrom, int(pos), ref_b, alt_b, rf, af, rr, ar, qc))
    return sites


# --------------------------------------------------------------------------- #
# het calling + block finding
# --------------------------------------------------------------------------- #
@dataclass
class HetSite:
    site: Site
    verdict: SBVerdict
    status: str  # "het" | "artifact" | "blacklist"
    reason: str


def classify_sites(
    sites: list[Site],
    blacklist: Blacklist,
    *,
    min_depth: int,
    min_alt_depth: int,
    vaf_low: float,
    vaf_high: float,
    sb_ratio_hard: float,
    sb_min_minor_depth: int,
    sb_sor_hard: float | None = 3.0,
    sb_phred_hard: float | None = None,
    qc_thresholds: dict | None = None,
) -> list[HetSite]:
    """Return het-looking candidates, labelled het / artifact / lowqc / blacklist.

    ``lowqc`` is tested AFTER the strand-bias arm on purpose, so its count is the INCREMENTAL
    number of sites the caller's own QC metrics remove beyond the rules already in place --
    which is the number worth knowing when deciding whether they earn their keep."""
    out: list[HetSite] = []
    for s in sites:
        # only het-looking sites are candidates
        if s.depth < min_depth or s.alt_depth < min_alt_depth:
            continue
        if not (vaf_low <= s.vaf <= vaf_high):
            continue
        v = strand_bias_verdict(
            s.ref_fwd, s.alt_fwd, s.ref_rev, s.alt_rev,
            ratio_hard=sb_ratio_hard, min_minor_depth=sb_min_minor_depth,
            sor_hard=sb_sor_hard, sb_hard=sb_phred_hard,
        )
        if in_blacklist(blacklist, s.chrom, s.pos):
            out.append(HetSite(s, v, "blacklist", "position blacklisted"))
        elif v.drop:
            out.append(HetSite(s, v, "artifact", "; ".join(v.reasons)))
        else:
            qc_drop, qc_reasons = qc_verdict(s.qc, qc_thresholds or {})
            if qc_drop:
                out.append(HetSite(s, v, "lowqc", "; ".join(qc_reasons)))
            else:
                out.append(HetSite(s, v, "het", ""))
    return out


def _bridge_runs(
    runs: list[tuple[int, int, int]],
    positions: list[int],
    bridge_gap: int,
    bridge_min_sites: int,
    bridge_min_len: int,
) -> list[tuple[int, int, int]]:
    """ANCHORED bridging: join two runs across a gap wider than ``max_gap`` only when BOTH sides are
    substantial blocks in their own right.

    A plain ``max_gap`` is a single knob doing two incompatible jobs. Raise it and isolated het calls
    scattered across the window chain into one meaningless block; leave it low and a genuinely
    divergent duplication shatters. The two divergent loci this pipeline has actually handled BOTH
    fracture at 4 kb: the Uganda CRT amplicon (two blocks split by 4-13 kb of identity) and the
    chr11 13-11++ segment, whose divergent sites span the full 70 kb but with internal gaps of
    7.7-14.5 kb in the strongest carriers (measured on the eLife 2024 Pattern-1 haplotype set:
    n=19-61 divergent microhap targets shattering into 5-8 runs at 4 kb).

    The asymmetry is the point: a stretch of identity between two dense blocks is EXPECTED under
    duplication-then-recombination (the copies agree where the parents agreed), whereas a lone het
    site 15 kb from anything is a mapping artifact or a stray. So an anchor must clear
    ``bridge_min_sites`` (and ``bridge_min_len``); non-anchor runs are never a bridge END, though
    they ARE absorbed when they sit between two anchors that bridge over them.

    Distinct from the AF/informativeness-weighted joining that was considered and dropped: this
    needs no population allele-frequency panel, only the block sizes already computed.
    """
    def is_anchor(r: tuple[int, int, int]) -> bool:
        return r[2] >= bridge_min_sites and (r[1] - r[0] + 1) >= bridge_min_len

    out: list[tuple[int, int, int]] = []
    i = 0
    while i < len(runs):
        cur = runs[i]
        if not is_anchor(cur):
            out.append(cur)
            i += 1
            continue
        j = i
        while True:
            # the next ANCHOR to the right (skipping small runs, which cannot terminate a bridge)
            k = next((m for m in range(j + 1, len(runs)) if is_anchor(runs[m])), None)
            if k is None or runs[k][0] - cur[1] > bridge_gap:
                break
            cur = (cur[0], runs[k][1], 0)
            j = k
        if j > i:
            # recount from the positions so absorbed small runs are included in n_sites
            cur = (cur[0], cur[1], sum(1 for p in positions if cur[0] <= p <= cur[1]))
        out.append(cur)
        i = j + 1
    return out


def find_blocks(
    positions: list[int],
    max_gap: int,
    bridge_gap: int = 0,
    bridge_min_sites: int = 5,
    bridge_min_len: int = 0,
) -> list[tuple[int, int, int]]:
    """Every maximal run of positions with internal gaps <= max_gap, in coordinate order.

    A duplication can carry more than one divergence block -- two divergent stretches separated by a
    span where the copies are identical (on the Uganda CRT amplicon: a gene-proximal block and a
    distal one, separated by 4-13 kb of identity). Reporting only the longest run would drop the
    other, which is how a gene-spanning block gets lost behind a denser one further along the window.
    ``find_block`` remains the single-best pick used for the primary/summary fields.

    With ``bridge_gap > max_gap`` the runs are then joined by ``_bridge_runs`` -- anchored bridging,
    which merges across the wider gap only between two substantial blocks. Default 0 = off, so the
    behaviour is unchanged unless asked for.
    """
    if not positions:
        return []
    positions = sorted(positions)
    runs: list[tuple[int, int, int]] = []
    cur_start = cur_prev = positions[0]
    cur_count = 1
    for p in positions[1:]:
        if p - cur_prev <= max_gap:
            cur_count += 1
            cur_prev = p
        else:
            runs.append((cur_start, cur_prev, cur_count))
            cur_start = cur_prev = p
            cur_count = 1
    runs.append((cur_start, cur_prev, cur_count))
    if bridge_gap > max_gap:
        runs = _bridge_runs(runs, positions, bridge_gap, bridge_min_sites, bridge_min_len)
    return runs


def find_block(
    positions: list[int],
    max_gap: int,
    bridge_gap: int = 0,
    bridge_min_sites: int = 5,
    bridge_min_len: int = 0,
) -> tuple[int, int, int] | None:
    """Longest run of positions with internal gaps <= max_gap. Returns (start,end,n_sites)."""
    runs = find_blocks(positions, max_gap, bridge_gap, bridge_min_sites, bridge_min_len)
    if not runs:
        return None
    return max(runs, key=lambda r: r[2])


@dataclass
class HetResult:
    sample: str
    chrom: str
    region_start: int
    region_end: int
    n_candidate: int
    n_het: int
    n_artifact: int
    n_blacklist: int
    block_start: int | None
    block_end: int | None
    block_len: int
    n_block_sites: int
    median_vaf: float | None
    median_sb: float | None
    fold_enrichment: float | None
    present: bool
    # sites that cleared the strand-bias arm but failed the caller's own QC metrics
    # (qc_verdict). 0 when no QC threshold is active.
    n_lowqc: int = 0
    gene: str = ""               # call-region label (for integrate joins)
    monoclonal: str = "unknown"  # "True" | "False" | "unknown" (from Fws, see fws.py)
    fws: float | None = None
    # why the block is NOT present ("" when present): no_block | short_block | few_sites |
    # low_fold_enrich | polyclonal. polyclonal is assigned in main() once monoclonality is known.
    reason: str = ""
    # gene body bounds (1-based inclusive) for the covers_gene flag in the BED name. None when the
    # caller did not supply them -> covers_gene=NA rather than a misleading FALSE.
    gene_start: int | None = None
    gene_end: int | None = None
    # EVERY run clearing min_block_len / min_block_sites / min_fold_enrich, as (start, end, n_sites)
    # in coordinate order -- a sample can carry several divergence blocks. block_start/block_end above
    # are the PRIMARY block (the qualifying one with the most sites), kept for the summary columns and
    # for downstream code that wants a single interval.
    blocks: list[tuple[int, int, int]] = field(default_factory=list)
    # widest gap BETWEEN consecutive qualifying blocks (bp), None with fewer than two. This is the
    # number that says what --bridge-gap would have to be to join them, so the gappiness of a locus
    # can be measured from a normal run before any bridging is enabled.
    max_block_gap: int | None = None


def covers_gene(
    block_start: int | None,
    block_end: int | None,
    gene_start: int | None,
    gene_end: int | None,
    call_type: str = "dup",
) -> str:
    """Does the divergence block hit the GENE BODY, not merely land somewhere in the wide call window?

    Same rule (and same field name) as naivecov's ``covers_gene`` so the two BED tracks mean the same
    thing side by side:

      * dup -- the amplification should ENCOMPASS the gene => block must span the whole gene body;
      * del -- the event only has to remove PART of the gene => any overlap of the gene body.

    Returns "TRUE" / "FALSE", or "NA" when there is no block or no gene bounds were supplied (an
    unknown must not read as FALSE).

    CAVEAT for dup, worth knowing before filtering on it: a het block's edges ARE its first and last
    divergent SNP -- it cannot extend past a het site by construction. Containment therefore requires
    divergent SNPs on BOTH flanks of the gene, which is strictly stronger than "the duplication spans
    the gene". On the CRT validation cohorts the containment test fails by as little as 44 bp on blocks
    that plainly cover the locus. Prefer overlap, or the presence of het sites inside the gene body
    (het_sites.tsv, status=="het"), when the question is "are the copies divergent AT this gene".
    """
    if block_start is None or block_end is None or gene_start is None or gene_end is None:
        return "NA"
    if call_type == "del":
        return "TRUE" if (block_start <= gene_end and block_end >= gene_start) else "FALSE"
    return "TRUE" if (block_start <= gene_start and block_end >= gene_end) else "FALSE"


def _call_type_for(gene: str) -> str:
    """hrp2/hrp3 are deletion loci; everything else is a duplication locus. Same rule as
    genotype.py::_load_call_regions and integrate.py, kept in sync by convention."""
    return "del" if gene.lower().startswith("hrp") else "dup"


def analyze(
    bam: str,
    ref: str,
    chrom: str,
    start: int,
    end: int,
    sample: str,
    *,
    trusted_sites: str | None = None,
    blacklist: Blacklist | None = None,
    q: int = 20,
    Q: int = 25,
    max_depth: int = 3000,
    min_depth: int = 20,
    min_alt_depth: int = 5,
    vaf_low: float = 0.3,
    max_gap: int = 4000,
    bridge_gap: int = 0,
    bridge_min_sites: int = 5,
    bridge_min_len: int = 0,
    sb_ratio_hard: float = 0.15,
    sb_min_minor_depth: int = 20,
    sb_sor_hard: float | None = 3.0,
    sb_phred_hard: float | None = None,
    qc_thresholds: dict | None = None,
    use_call: bool = True,
    skip_indels: bool = True,
    min_block_len: int = 1000,
    min_block_sites: int = 5,
    min_fold_enrich: float = 2.0,
    gene_start: int | None = None,
    gene_end: int | None = None,
    present_gene_flank: int = 2000,
) -> tuple[HetResult, list[HetSite]]:
    region = f"{chrom}:{start}-{end}"
    # symmetric het window about 0.5: vaf_low sets the whole window [vaf_low, 1 - vaf_low]
    vaf_high = 1.0 - vaf_low
    check_qc_available(qc_thresholds or {}, use_call)
    sites = iter_sites(bam, ref, region, trusted_sites, q, Q, max_depth,
                       use_call=use_call, skip_indels=skip_indels)
    # A threshold whose tag no site carried filtered nothing and would otherwise look clean.
    missing = unpopulated_qc_tags(sites, qc_thresholds or {})
    if missing:
        print(f"hetblock: WARNING no site in {region} carried {', '.join(missing)}; "
              "those thresholds filtered nothing", file=sys.stderr)
    classified = classify_sites(
        sites, blacklist or {},
        min_depth=min_depth, min_alt_depth=min_alt_depth,
        vaf_low=vaf_low, vaf_high=vaf_high,
        sb_ratio_hard=sb_ratio_hard, sb_min_minor_depth=sb_min_minor_depth,
        sb_sor_hard=sb_sor_hard, sb_phred_hard=sb_phred_hard,
        qc_thresholds=qc_thresholds,
    )
    het = [h for h in classified if h.status == "het"]
    n_artifact = sum(1 for h in classified if h.status == "artifact")
    n_blacklist = sum(1 for h in classified if h.status == "blacklist")
    n_lowqc = sum(1 for h in classified if h.status == "lowqc")

    return summarize(
        [(h.site.pos, h.site.vaf, h.verdict.sb_phred) for h in het],
        n_candidate=len(classified), n_artifact=n_artifact, n_blacklist=n_blacklist,
        n_lowqc=n_lowqc,
        sample=sample, chrom=chrom, start=start, end=end,
        max_gap=max_gap, bridge_gap=bridge_gap, bridge_min_sites=bridge_min_sites,
        bridge_min_len=bridge_min_len,
        min_block_len=min_block_len, min_block_sites=min_block_sites,
        min_fold_enrich=min_fold_enrich,
        gene_start=gene_start, gene_end=gene_end, present_gene_flank=present_gene_flank,
    ), classified


def summarize(
    het: "list[tuple[int, float, float]]",
    *,
    n_candidate: int,
    n_artifact: int,
    n_blacklist: int,
    n_lowqc: int = 0,
    sample: str,
    chrom: str,
    start: int,
    end: int,
    max_gap: int = 4000,
    bridge_gap: int = 0,
    bridge_min_sites: int = 5,
    bridge_min_len: int = 0,
    min_block_len: int = 1000,
    min_block_sites: int = 5,
    min_fold_enrich: float = 2.0,
    gene_start: int | None = None,
    gene_end: int | None = None,
    present_gene_flank: int = 2000,
) -> HetResult:
    """Turn surviving het sites into a HetResult: find every qualifying divergence block, pick the
    primary, and decide `present`.

    ``het`` is the status=="het" survivors as (pos, vaf, sb_phred) -- deliberately NOT HetSite, so
    this can be driven either by ``analyze`` (fresh from a BAM) or from a published
    ``het_sites.tsv`` without a pileup. Keeping it in one place is what stops the two paths drifting;
    see bin/backfill_from_results.py.
    """
    het = sorted(het)
    het_pos = [p for p, _, _ in het]
    window_len = end - start + 1

    def _score(run: tuple[int, int, int]):
        """(block_len, fold_enrichment, qualifies?) for one run, using hetblock's density rule:
        in-run site density vs the density everywhere else in the call window."""
        bs, be, n = run
        blen = be - bs + 1
        n_out = len(het_pos) - n
        out_density = n_out / max(window_len - blen, 1)
        f = (n / blen / out_density) if out_density > 0 else float("inf")
        ok = blen >= min_block_len and n >= min_block_sites and (f >= min_fold_enrich or out_density == 0)
        return blen, f, ok

    runs = find_blocks(het_pos, max_gap, bridge_gap, bridge_min_sites, bridge_min_len)
    qualifying = [r for r in runs if _score(r)[2]]

    # `present` answers "are the copies divergent AT THIS GENE", so a qualifying block has to reach
    # the gene body (+/- present_gene_flank). It is NOT "a qualifying block exists somewhere in the
    # call window": these windows are mostly not gene -- plasmepsin2 is 1.4 kb of an 84 kb window
    # (1.6%), MDR1 4.3 kb of 213 kb -- so window-wide presence lets divergence anywhere set the flag
    # (on the published cohorts that read 3 -> 63 plasmepsin2 samples, every one of them off-gene).
    # The off-gene blocks are still REPORTED -- they are real, and a novel duplication elsewhere in
    # the window is worth seeing -- just not as evidence about this gene; see write_block_bed.
    # With no gene bounds supplied, fall back to window-wide presence.
    if gene_start is None or gene_end is None:
        near_gene = list(qualifying)
    else:
        lo, hi = gene_start - present_gene_flank, gene_end + present_gene_flank
        near_gene = [(bs, be, n) for bs, be, n in qualifying if bs <= hi and be >= lo]
    present = bool(near_gene)

    # PRIMARY block -> the summary's single-interval columns. Prefer the qualifying run with the most
    # sites; with none qualifying, fall back to the overall best run so `reason` explains the real
    # near-miss. (Picking the primary from the qualifying set matters: the densest run in the window
    # is not always one that passes, and block_start/block_end must never point at a rejected run
    # while present is True.)
    pool = qualifying or runs
    block = max(pool, key=lambda r: r[2]) if pool else None

    block_start = block_end = None
    block_len = n_block_sites = 0
    median_vaf = median_sb = fold = None

    if block:
        block_start, block_end, n_block_sites = block
        block_len, fold, _ = _score(block)
        in_sites = [(p, v, sb) for p, v, sb in het if block_start <= p <= block_end]
        median_vaf = median(v for _, v, _ in in_sites) if in_sites else None
        # median strand-bias of the block, reported as a diagnostic: a real divergent-copy block is
        # strand-balanced (low Phred); a collapsed-paralog/mismapping block carries residual bias.
        # (No gate: once the artifact blacklist masks the repeat/paralog loci, gating on median SB
        # is redundant and can clip a genuine block to a few high-SB survivors.)
        median_sb = median(sb for _, _, sb in in_sites) if in_sites else None

    # why not present (for the BED name + summary); polyclonal is layered on later in main()
    if present:
        reason = ""
    elif qualifying:
        reason = "off_gene"          # blocks cleared every threshold, none reaches the gene body
    elif not block:
        reason = "no_block"
    elif block_len < min_block_len:
        reason = "short_block"
    elif n_block_sites < min_block_sites:
        reason = "few_sites"
    else:
        reason = "low_fold_enrich"

    q = sorted(qualifying)
    max_block_gap = max((q[i + 1][0] - q[i][1] for i in range(len(q) - 1)), default=None)

    return HetResult(
        sample, chrom, start, end,
        n_candidate=n_candidate, n_het=len(het),
        n_artifact=n_artifact, n_blacklist=n_blacklist, n_lowqc=n_lowqc,
        block_start=block_start, block_end=block_end, block_len=block_len,
        n_block_sites=n_block_sites,
        median_vaf=median_vaf,
        median_sb=median_sb,
        fold_enrichment=(None if fold == float("inf") else fold),
        present=present,
        reason=reason,
        blocks=q,
        max_block_gap=max_block_gap,
        gene_start=gene_start,
        gene_end=gene_end,
    )


# --------------------------------------------------------------------------- #
# output + CLI
# --------------------------------------------------------------------------- #
def _resolve_region(args) -> tuple[str, int, int]:
    if args.region:
        chrom, coords = args.region.split(":")
        s, e = coords.split("-")
        return chrom, int(s), int(e)
    if args.call_regions and args.gene:
        with open(args.call_regions, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["gene"] == args.gene:
                    return row["chrom"], int(row["call_start"]), int(row["call_end"])
        raise SystemExit(f"gene {args.gene!r} not found in {args.call_regions}")
    raise SystemExit("provide --region CHROM:START-END, or --call-regions TSV + --gene")


def write_sites_tsv(sample: str, classified: list[HetSite], out_fn: str | Path) -> None:
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    with out_fn.open("w") as fo:
        fo.write(
            "\t".join(
                ["sample", "chrom", "pos", "ref", "alt", "depth", "vaf",
                 "vaf_fwd", "vaf_rev", "sb_phred", "sor", *[t.lower() for t in QC_TAGS],
                 "status", "reason"]
            ) + "\n"
        )
        for h in classified:
            s = h.site
            fo.write(
                "\t".join(str(x) for x in [
                    sample, s.chrom, pos0(s.pos), s.ref, s.alt, s.depth, f"{s.vaf:.4f}",
                    f"{h.verdict.vaf_fwd:.4f}", f"{h.verdict.vaf_rev:.4f}",
                    f"{h.verdict.sb_phred:.1f}", f"{h.verdict.sor:.3f}",
                    *[("" if s.qc.get(t) is None else f"{s.qc[t]:.4g}") for t in QC_TAGS],
                    h.status, h.reason,
                ]) + "\n"
            )


def write_summary_tsv(result: HetResult, out_fn: str | Path) -> None:
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "sample", "gene", "chrom", "region_start", "region_end", "n_candidate", "n_het",
        "n_artifact", "n_blacklist", "n_lowqc", "block_start", "block_end", "block_len",
        "n_block_sites", "median_vaf", "median_sb", "fold_enrichment", "present",
        "reason", "monoclonal", "fws", "n_blocks", "max_block_gap", "blocks",
    ]
    def fmt(c: str) -> str:
        if c == "n_blocks":
            return str(len(result.blocks))
        if c == "blocks":
            # every qualifying block as "start-end:nsites", ';'-joined, coordinate order. Lets
            # integrate.py co-locate coverage against ANY block rather than only the primary one.
            # blocks are held 1-based inclusive internally; report 0-based half-open
            return ";".join("%d-%d:%d" % (*interval0(a, b), n) for a, b, n in result.blocks)
        v = getattr(result, c)
        if v is None:
            return ""
        # Coordinates are held 1-based inclusive throughout the module (the blacklist and the
        # pileup both work in VCF space); the REPORT is 0-based half-open like every other output,
        # so only the interval STARTS move -- see pf_cnv.coords.interval0.
        if c in ("region_start", "block_start"):
            return str(pos0(v))
        if c in ("median_vaf", "fws"):
            return f"{v:.4f}"
        if c == "median_sb":
            return f"{v:.1f}"
        return str(v)

    with out_fn.open("w") as fo:
        fo.write("\t".join(cols) + "\n")
        fo.write("\t".join(fmt(c) for c in cols) + "\n")


def write_block_bed(result: HetResult, out_fn: str | Path, sub_fn: str | Path | None = None,
                    present_gene_flank: int = 2000) -> None:
    """Write the divergence block as BED6, routed by outcome so the MAIN track holds only the calls
    that matter (present, interpretable) and the caller doesn't have to filter afterwards:

      * EVERY qualifying block on a non-polyclonal sample -> ``out_fn`` (blocks/het/), one row each.
        The gene relationship is two named fields (pf_cnv.blockbed): ``overlaps_gene`` for a bare
        overlap with the gene body, ``near_gene`` for the gene body +/- flank -- the latter is what
        the retired ``present``/``off_gene`` token meant. The summary TSV keeps ``reason=off_gene``.
      * NO block qualified (few_sites / short_block / low_fold_enrich), non-polyclonal
                                                   -> ``sub_fn``  (blocks/het_subthreshold/), if given
      * POLYCLONAL sample                          -> EXCLUDED from both (het VAF is not interpretable
                                                      when ~0.5-VAF sites are mixed strains, not copies)
      * no block                                   -> both files empty

    A sample can carry SEVERAL divergence blocks (two divergent stretches separated by a span where
    the copies are identical), so the main track gets one row per qualifying block, in coordinate
    order -- reporting only the densest run silently drops a gene-spanning block sitting behind it.
    The sub-threshold track stays single-row: nothing qualified, so there is one near-miss to explain.

    name = sample|gene|<present|subthreshold:<reason>>|nsites<N>|covers_gene=<TRUE|FALSE|NA>; score =
    n_block_sites, UNCAPPED (may exceed the BED 1000 max -- intentional; the count is also in the
    name). strand always '+'. nsites and covers_gene are per-ROW, so the rows of a multi-block sample
    are distinguishable. covers_gene says whether that block hits the GENE BODY rather than merely
    landing somewhere in the wide call window -- see covers_gene() for the rule and its caveat. Both
    files are always created (possibly empty) so publishing never fails on a missing path."""
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    sub_path = Path(sub_fn) if sub_fn else None
    if sub_path:
        sub_path.parent.mkdir(parents=True, exist_ok=True)

    has_block = result.block_start is not None and result.block_end is not None
    polyclonal = result.monoclonal == "False"

    # BED is 0-based half-open; block_start/end are 1-based inclusive.
    # Shared schema across every blocks/*.bed -- see pf_cnv.blockbed. The old third token
    # (`present`/`off_gene`) is gone: it duplicated the gene relationship that overlaps_gene now
    # states explicitly, and NJH preferred the explicit form.
    def _row(bs: int, be: int, n: int, sub: str) -> str:
        s0 = bs - 1
        # `near_gene` is hetblock's THIRD extra and it is not decoration: the shared
        # `overlaps_gene` is a bare overlap, while the old `present`/`off_gene` token it replaces
        # was gene body +/- present_gene_flank (2 kb). Dropping the flank would silently invert
        # exactly the near-misses it exists for -- a block 1.5 kb off the gene reads present today
        # and would read overlaps_gene=FALSE. So the flanked predicate is kept alongside, and
        # `grep '|near_gene=TRUE|'` replaces the documented `grep '|present|'` idiom.
        nm = blockbed.name(result.sample, result.gene, "het_block", s0, be,
                           result.gene_start, result.gene_end,
                           f"nsites={n}", f"subthreshold={sub}")
        nm += f"|near_gene={'TRUE' if _near_gene(bs, be) else 'FALSE'}"
        return f"{result.chrom}\t{s0}\t{be}\t{nm}\t{n}\t+\n"

    def _overlaps_gene(bs: int, be: int) -> bool:
        if result.gene_start is None or result.gene_end is None:
            return False
        return blockbed.overlaps(bs - 1, be, result.gene_start, result.gene_end)

    # Every qualifying block goes to the MAIN track. The gene relationship is now stated by two
    # named fields instead of the old `present`/`off_gene` token (see pf_cnv.blockbed):
    #   overlaps_gene=TRUE  -- the block touches the gene body itself (bare overlap, no flank)
    #   near_gene=TRUE      -- it reaches the gene body +/- present_gene_flank; this is the old
    #                          `present`, and `grep '|near_gene=TRUE|'` is the gene-level idiom
    # Blocks that are neither stay visible (a novel duplication elsewhere in a 213 kb window is
    # worth seeing, just not as evidence about the gene).
    # NB the summary TSV keeps its own `present` COLUMN untouched -- integrate.py reads that, not
    # these names, so this rename is cosmetic with respect to calling.
    def _near_gene(bs: int, be: int) -> bool:
        if result.gene_start is None or result.gene_end is None:
            return True
        return (bs <= result.gene_end + present_gene_flank
                and be >= result.gene_start - present_gene_flank)

    main_lines = ""
    if result.blocks and not polyclonal:
        main_lines = "".join(_row(bs, be, n, "none") for bs, be, n in result.blocks)
    sub_line = ""
    if has_block and not result.blocks and not polyclonal:
        # A ONE-SITE subthreshold block that does not even touch the gene is a single het call
        # somewhere in a call window up to 500 kb wide -- noise, and it dominated the file. Keep
        # the singleton when it lands ON the gene, where one divergent site is worth seeing.
        keep = (result.n_block_sites > 1
                or _overlaps_gene(result.block_start, result.block_end))
        if keep:
            sub_line = _row(result.block_start, result.block_end, result.n_block_sites,
                            result.reason or "subthreshold")

    out_fn.write_text(main_lines)
    if sub_path:
        sub_path.write_text(sub_line)


def _opt_float(v):
    """A threshold, or ``none``/``off`` to switch that arm off (plasgenomicsutils' convention)."""
    t = str(v).strip().lower()
    return None if t in ("none", "off", "") else float(v)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--sample", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--ref", required=True, help="reference FASTA (indexed)")
    p.add_argument("--region", help="CHROM:START-END (1-based)")
    p.add_argument("--call-regions", help="call_regions.onebased.tsv (use with --gene)")
    p.add_argument("--gene", help="gene row to look up in --call-regions")
    p.add_argument("--trusted-sites", help="OPTIONAL VCF/BED of trusted biallelic SNPs")
    p.add_argument("--blacklist", help="BED of known-artifact positions to hard-exclude")
    p.add_argument("--out-prefix", required=True, help="output prefix (.het_sites.tsv / .het_summary.tsv)")
    # thresholds
    p.add_argument("--mpileup-q", type=int, default=20)
    p.add_argument("--mpileup-Q", type=int, default=25)
    p.add_argument("--max-depth", type=int, default=3000)
    p.add_argument("--min-depth", type=int, default=20)
    p.add_argument("--min-alt-depth", type=int, default=5)
    p.add_argument("--vaf-low", type=float, default=0.3,
                   help="lower bound of the het VAF window; upper bound is 1 - vaf_low (symmetric)")
    p.add_argument("--max-gap", type=int, default=4000)
    p.add_argument("--bridge-gap", type=int, default=0,
                   help="ANCHORED bridging: join two blocks across a gap up to this many bp when "
                        "BOTH are at least --bridge-min-sites sites (and --bridge-min-len bp). 0 or "
                        "anything <= --max-gap disables it. Raising --max-gap instead would also "
                        "chain isolated single het calls; this only joins block to block. Run "
                        "without it first and read max_block_gap from the summary to see what a "
                        "locus actually needs.")
    p.add_argument("--bridge-min-sites", type=int, default=5,
                   help="sites a run needs to anchor a bridge (see --bridge-gap)")
    p.add_argument("--bridge-min-len", type=int, default=0,
                   help="bp a run needs to anchor a bridge; 0 = no length requirement")
    p.add_argument("--sb-ratio-hard", type=float, default=0.15)
    p.add_argument("--sb-min-minor-depth", type=int, default=20)
    # --- caller's own QC metrics (need `bcftools call`; mirrors plasgenomicsutils
    #     hard_qc_filter --caller bcftools, so the two codebases ask the same questions) ---
    p.add_argument("--no-call", dest="use_call", action="store_false",
                   help="skip `bcftools call` and pile up only. Disables every QC threshold "
                        "below (they read INFO tags only `call` writes) -- hetblock refuses "
                        "rather than filtering nothing silently.")
    p.add_argument("--keep-indels", dest="skip_indels", action="store_false",
                   help="do not pass mpileup -I. Indels are discarded anyway; -I is on by "
                        "default because it makes the chain faster than the old one.")
    p.add_argument("--min-mq", type=_opt_float, default=55.0,
                   help="drop sites whose RMS mapping quality is below this (default 55; "
                        "'none' to switch off)")
    p.add_argument("--max-bias-z", type=_opt_float, default=5.0,
                   help="mapping-quality bias: drop |MQBZ| or |MQSBZ| above this (default 5). "
                        "Alt reads mismapping relative to ref is the paralog signature.")
    p.add_argument("--read-pos-z", type=_opt_float, default=5.0,
                   help="drop |RPBZ| or |SCBZ| above this (default 5) -- the alt sits at read "
                        "ends or inside soft-clips")
    p.add_argument("--bqbz-z", type=_opt_float, default=None,
                   help="OPTIONAL base-quality bias: drop |BQBZ| above this")
    p.add_argument("--max-mq0f", type=_opt_float, default=None,
                   help="OPTIONAL: drop sites whose MQ0 read fraction exceeds this")
    p.add_argument("--sb-sor-hard", type=_opt_float, default=3.0,
                   help="strand bias as an EFFECT SIZE: drop if GATK StrandOddsRatio > this "
                        "(default 3, GATK's own cutoff; 'none' to switch off)")
    p.add_argument("--sb-phred-hard", type=_opt_float, default=None,
                   help="OPTIONAL extra arm: drop if Fisher strand-bias Phred > this. Off by "
                        "default -- it is a p-value, so a fixed cutoff is a different filter at "
                        "every depth (see strand_odds_ratio). Use --sb-sor-hard.")
    p.add_argument("--min-block-len", type=int, default=1000)
    p.add_argument("--min-block-sites", type=int, default=5)
    p.add_argument("--min-fold-enrich", type=float, default=2.0)
    # monoclonality gate: het-block VAF is only interpretable in monoclonal samples (in a
    # polyclonal infection ~0.5-VAF sites come from mixed strains, not duplicated copies).
    p.add_argument("--monoclonal", choices=["True", "False", "unknown"], default="unknown",
                   help="monoclonality from Fws (see fws.py)")
    p.add_argument("--fws", type=float, help="Fws value to record in the summary")
    p.add_argument("--gene-label", default="", help="gene/call-region label written to the summary")
    p.add_argument("--gene-start", type=int,
                   help="gene body start (1-based inclusive); drives covers_gene in the BED name. "
                        "Falls back to the gene_start column of --call-regions when --gene is given.")
    p.add_argument("--gene-end", type=int,
                   help="gene body end (1-based inclusive); see --gene-start")
    p.add_argument("--present-gene-flank", type=int, default=2000,
                   help="a qualifying block counts toward `present` only if it reaches the gene body "
                        "+/- this many bp; blocks further out are still reported, tagged off_gene")
    p.add_argument("--require-monoclonal", action="store_true",
                   help="force present=False when --monoclonal False (do not call het duplications "
                        "in polyclonal samples)")
    args = p.parse_args(argv)

    chrom, start, end = _resolve_region(args)
    if (args.gene_start is None) != (args.gene_end is None):
        raise SystemExit("--gene-start and --gene-end must be given together")
    gene_start, gene_end = args.gene_start, args.gene_end
    # --call-regions already carries the gene body -- use it when the bounds weren't passed explicitly
    if gene_start is None and args.call_regions and args.gene:
        with open(args.call_regions, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["gene"] == args.gene:
                    gene_start, gene_end = int(row["gene_start"]), int(row["gene_end"])
                    break
    result, classified = analyze(
        args.bam, args.ref, chrom, start, end, args.sample,
        trusted_sites=args.trusted_sites,
        blacklist=load_blacklist(args.blacklist),
        q=args.mpileup_q, Q=args.mpileup_Q, max_depth=args.max_depth,
        min_depth=args.min_depth, min_alt_depth=args.min_alt_depth,
        vaf_low=args.vaf_low, max_gap=args.max_gap,
        bridge_gap=args.bridge_gap, bridge_min_sites=args.bridge_min_sites,
        bridge_min_len=args.bridge_min_len,
        sb_ratio_hard=args.sb_ratio_hard, sb_min_minor_depth=args.sb_min_minor_depth,
        sb_sor_hard=args.sb_sor_hard, sb_phred_hard=args.sb_phred_hard,
        qc_thresholds={"min_mq": args.min_mq, "max_bias_z": args.max_bias_z,
                       "read_pos_z": args.read_pos_z, "bqbz_z": args.bqbz_z,
                       "max_mq0f": args.max_mq0f},
        use_call=args.use_call, skip_indels=args.skip_indels,
        min_block_len=args.min_block_len, min_block_sites=args.min_block_sites,
        min_fold_enrich=args.min_fold_enrich,
        gene_start=gene_start, gene_end=gene_end,
        present_gene_flank=args.present_gene_flank,
    )
    result.gene = args.gene_label or (args.gene or "")
    result.monoclonal = args.monoclonal
    result.fws = args.fws
    if args.monoclonal == "False":
        # polyclonal: ~0.5-VAF sites are mixed strains, not duplicated copies -> not interpretable.
        # Record the reason and (if requested) drop present; the BED writer excludes it either way.
        result.reason = "polyclonal"
        if args.require_monoclonal:
            result.present = False

    write_sites_tsv(args.sample, classified, f"{args.out_prefix}.het_sites.tsv")
    write_summary_tsv(result, f"{args.out_prefix}.het_summary.tsv")
    write_block_bed(result, f"{args.out_prefix}.het_block.bed",
                    f"{args.out_prefix}.het_block.subthreshold.bed",
                    present_gene_flank=args.present_gene_flank)

    mode = "trusted" if args.trusted_sites else "de-novo"
    print(
        f"hetblock[{mode}] {args.sample} {chrom}:{start}-{end}: "
        f"{result.n_het} het, {result.n_artifact} artifact-dropped, "
        f"{result.n_blacklist} blacklisted; "
        f"{len(result.blocks)} qualifying block(s); primary={result.block_start}-{result.block_end} "
        f"({result.n_block_sites} sites, median VAF="
        f"{result.median_vaf if result.median_vaf is None else round(result.median_vaf,3)}"
        f", median SB="
        f"{result.median_sb if result.median_sb is None else round(result.median_sb,1)}"
        f"), present={result.present}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
