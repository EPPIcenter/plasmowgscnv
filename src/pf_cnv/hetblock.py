"""Heterozygosity-block caller.

In a monoclonal haploid, a contiguous block of ~0.5-VAF SNPs is a duplication of divergent
copies. This signal is independent of coverage and of any SV caller, and does not depend on where
the junction is, so it can find duplication architectures that faceaway (fixed curated breakpoints)
cannot.

Design:

* Trusted sites are optional. If ``--trusted-sites`` is given (VCF or BED), VAF is computed only
  at those positions; otherwise biallelic SNPs are called de novo within the region.
* Every candidate, de novo or trusted, passes through a strand-bias artifact filter. A real
  het/CNV allele is strand-balanced; an Illumina sequence-specific error (SSE, Nakamura 2011) is
  strand-restricted and can land at the 0.25/0.33 VAF a 3-4 copy locus would show. See
  docs/strand_bias_artifact_exclusion.md.
* A position blacklist (assets/het_artifact_blacklist.bed) hard-excludes tandem-repeat and
  paralogous-gene loci where mismapping pileups fake a divergent-copy het block.

The median VAF of the block's het sites is reported, but copy number is not inferred from it: with
more than 2 copies or multiple distinct haplotypes the VAF -> CN mapping is ambiguous (a median of
~0.50 could be 2 copies, or 4 copies as two pairs).

The het VAF window is symmetric about 0.5: a single ``vaf_low`` sets the window to
[vaf_low, 1 - vaf_low].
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

    SOR is an effect size, so unlike a Fisher p-value it does not grow with depth. sWGA depth varies
    widely within one sample, and a p-value cutoff would be a different filter in every window.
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

    Strand bias is tested as SOR (``sor_hard``; 3 is GATK's own cutoff). ``sb_hard`` adds a Fisher
    Phred cutoff and is off by default: see :func:`strand_odds_ratio` for why. The Phred value is
    computed and reported either way."""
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

#: threshold name -> (INFO tag(s) it reads, comparison). Matches plasgenomicsutils'
#: `_bcftools_qc_expr` / `_BCFTOOLS_QC_NEEDS`. The *BZ tags are tested on abs(): closer to 0 is
#: better, and an artifact can lean either way.
QC_RULES = {
    "min_mq":     (("MQ",),            "lt"),   # site RMS mapping quality
    "max_bias_z": (("MQBZ", "MQSBZ"),  "abs"),  # alt reads mismapped, or MQ skewed by strand
    "read_pos_z": (("RPBZ", "SCBZ"),   "abs"),  # alt sits at read ends / in soft-clips
    "bqbz_z":     (("BQBZ",),          "abs"),  # alt base qualities skewed
    "max_mq0f":   (("MQ0F",),          "gt"),   # fraction of MQ0 reads
}


def qc_verdict(qc: dict, thresholds: dict) -> tuple[bool, list[str]]:
    """Drop verdict from the caller's own QC metrics. Returns (drop, reasons).

    An absent tag never drops a site, so a threshold on a tag the callset lacks would silently pass
    everything. :func:`check_qc_available` guards against that before the run and
    :func:`unpopulated_qc_tags` after it.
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

    Of the tags used here, `bcftools mpileup` alone writes only MQ0F; MQ and every *BZ tag need
    `bcftools call`. Without this guard those thresholds would match nothing and report a clean
    callset.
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
            "the call step.")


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

    Stored as {chrom: (starts, ends)} with parallel sorted lists (1-based inclusive). Membership:
    see ``in_blacklist``.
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
    # bcftools' own per-site QC metrics (QC_TAGS). Only populated when the pileup is run through
    # `bcftools call`. Missing/"." is None, which is never a reason to drop.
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

    ``use_call`` inserts ``bcftools call -m``, the only way to obtain most of the per-site QC metrics
    that :func:`qc_verdict` reads (see :func:`check_qc_available`). ``skip_indels`` (``-I``) loses
    nothing, because indels are discarded below anyway, and it saves time.
    """
    bcf = _bcftools()
    # --ignore-RG: pile the whole BAM up as one sample. A BAM with several @RG SM values otherwise
    # emits one FORMAT column per sample, and `[%ADF]`/`[%ADR]` concatenates their "ref,alt" strings
    # with no separator ("69,1" + "62,0" -> "69,162,0"). The `.split(",")[:2]` below would then read
    # a bogus alt depth and fake a het at every covered site.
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

    # --ploidy 2 so `call` can express a het. hetblock never reads GT, but a haploid model would
    # collapse the sites this tool looks for.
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
                    qc[tag] = None          # "."
        sites.append(Site(chrom, int(pos), ref_b, alt_b, rf, af, rr, ar, qc))
    return sites


# --------------------------------------------------------------------------- #
# het calling + block finding
# --------------------------------------------------------------------------- #
@dataclass
class HetSite:
    site: Site
    verdict: SBVerdict
    status: str  # "het" | "artifact" | "lowqc" | "blacklist"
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

    ``lowqc`` is tested after the strand-bias arm, so its count is the number of sites the caller's
    own QC metrics remove beyond that arm."""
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
    """Anchored bridging: join two runs across a gap wider than ``max_gap`` only when both sides are
    substantial blocks in their own right.

    Raising ``max_gap`` instead would chain isolated het calls scattered across the window into one
    meaningless block. A stretch of identity between two dense blocks is expected in a duplication
    whose copies share sequence there, whereas a lone het site far from anything is likely an artifact.

    An anchor must have at least ``bridge_min_sites`` sites and span ``bridge_min_len`` bp. Other runs
    never end a bridge, but they are absorbed when they sit between two anchors that are joined.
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
            # the next anchor to the right (smaller runs cannot terminate a bridge)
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

    A duplication can carry more than one divergence block: divergent stretches separated by a span
    where the copies are identical. ``find_block`` picks the single best one.

    With ``bridge_gap > max_gap`` the runs are then joined by ``_bridge_runs``, which merges across
    the wider gap only between two substantial blocks. The default 0 disables this.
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
    """The run with the most sites (internal gaps <= max_gap). Returns (start,end,n_sites)."""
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
    # why the block is not present ("" when present): no_block | short_block | few_sites |
    # low_fold_enrich | off_gene | polyclonal. polyclonal is assigned in main().
    reason: str = ""
    # gene body bounds (1-based inclusive) for the gene fields in the BED name. None when the
    # caller did not supply them.
    gene_start: int | None = None
    gene_end: int | None = None
    # Every run clearing min_block_len / min_block_sites / min_fold_enrich, as (start, end, n_sites)
    # in coordinate order. block_start/block_end above are the primary block (the qualifying one with
    # the most sites, or the best non-qualifying run when none qualifies).
    blocks: list[tuple[int, int, int]] = field(default_factory=list)
    # Widest gap between consecutive qualifying blocks (bp), None with fewer than two: the
    # --bridge-gap value that would be needed to join them.
    max_block_gap: int | None = None


def covers_gene(
    block_start: int | None,
    block_end: int | None,
    gene_start: int | None,
    gene_end: int | None,
    call_type: str = "dup",
) -> str:
    """Does the divergence block hit the gene body, not merely land somewhere in the wide call window?

    Same rule as naivecov's ``covers_gene``:

      * dup -- the amplification should encompass the gene => block must span the whole gene body;
      * del -- the event only has to remove part of the gene => any overlap of the gene body.

    Returns "TRUE" / "FALSE", or "NA" when there is no block or no gene bounds were supplied (an
    unknown must not read as FALSE).

    For dup this is stricter than "the duplication spans the gene": a het block's edges are its first
    and last divergent SNP, so containment needs divergent SNPs on both flanks. To ask whether the
    copies are divergent at this gene, prefer overlap, or het sites inside the gene body
    (het_sites.tsv, status=="het").
    """
    if block_start is None or block_end is None or gene_start is None or gene_end is None:
        return "NA"
    if call_type == "del":
        return "TRUE" if (block_start <= gene_end and block_end >= gene_start) else "FALSE"
    return "TRUE" if (block_start <= gene_start and block_end >= gene_end) else "FALSE"


def _call_type_for(gene: str) -> str:
    """hrp2/hrp3 are deletion loci; everything else is a duplication locus. Must match the same rule
    in genotype.py::_load_call_regions and integrate.py."""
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

    ``het`` is the status=="het" survivors as (pos, vaf, sb_phred) tuples, not HetSite, so this can
    be driven from a BAM (``analyze``) or from an existing ``het_sites.tsv`` without a pileup.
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

    # `present` answers "are the copies divergent at this gene", so a qualifying block has to reach
    # the gene body (+/- present_gene_flank). Call windows are mostly not gene, so presence anywhere in
    # the window would say little about it. Off-gene blocks are still reported (see write_block_bed).
    # With no gene bounds supplied, fall back to window-wide presence.
    if gene_start is None or gene_end is None:
        near_gene = list(qualifying)
    else:
        lo, hi = gene_start - present_gene_flank, gene_end + present_gene_flank
        near_gene = [(bs, be, n) for bs, be, n in qualifying if bs <= hi and be >= lo]
    present = bool(near_gene)

    # Primary block -> the summary's single-interval columns: the qualifying run with the most sites.
    # With none qualifying, use the best run overall so `reason` explains the near-miss. The run with
    # the most sites in the window does not always qualify, so qualifying runs come first.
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
        # Diagnostic only: a real divergent-copy block is strand-balanced (low Phred), while a
        # collapsed-paralog or mismapping block carries residual bias.
        median_sb = median(sb for _, _, sb in in_sites) if in_sites else None

    # why not present (for the BED name + summary); main() overrides this for polyclonal samples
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
            # every qualifying block as "start-end:nsites", ';'-joined, in coordinate order, so
            # integrate.py can co-locate coverage against any of them. Held 1-based inclusive,
            # reported 0-based half-open.
            return ";".join("%d-%d:%d" % (*interval0(a, b), n) for a, b, n in result.blocks)
        v = getattr(result, c)
        if v is None:
            return ""
        # Coordinates are held 1-based inclusive throughout the module (the blacklist and the pileup
        # both work in VCF space) and reported 0-based half-open, so only the interval starts move
        # (see pf_cnv.coords.interval0).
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
    """Write the divergence blocks as BED6, routed by outcome:

      * every qualifying block on a non-polyclonal sample -> ``out_fn`` (blocks/het/), one row each,
        in coordinate order;
      * no block qualified (few_sites / short_block / low_fold_enrich), non-polyclonal
                                        -> ``sub_fn`` (blocks/het_subthreshold/), if given; one row for
                                           the best near-miss;
      * polyclonal sample               -> excluded from both (~0.5-VAF sites are mixed strains, not
                                           copies);
      * no block                        -> both files empty.

    The name follows pf_cnv.blockbed, with ``nsites=<N>`` and ``subthreshold=<reason|none>`` as the two
    extras, plus a trailing ``near_gene=<TRUE|FALSE>``:

      * overlaps_gene -- the block touches the gene body itself (no flank)
      * near_gene     -- it reaches the gene body +/- present_gene_flank, the rule behind the summary's
                         ``present``; TRUE when the gene bounds are unknown

    score = number of het sites, uncapped (may exceed the BED maximum of 1000). Strand is always '+'.
    Both files are always created (possibly empty) so publishing never fails on a missing path."""
    out_fn = Path(out_fn)
    out_fn.parent.mkdir(parents=True, exist_ok=True)
    sub_path = Path(sub_fn) if sub_fn else None
    if sub_path:
        sub_path.parent.mkdir(parents=True, exist_ok=True)

    has_block = result.block_start is not None and result.block_end is not None
    polyclonal = result.monoclonal == "False"

    # BED is 0-based half-open; block_start/end are 1-based inclusive.
    def _row(bs: int, be: int, n: int, sub: str) -> str:
        s0 = bs - 1
        # near_gene is separate from overlaps_gene because a block just outside the gene body
        # still counts toward `present`.
        nm = blockbed.name(result.sample, result.gene, "het_block", s0, be,
                           result.gene_start, result.gene_end,
                           f"nsites={n}", f"subthreshold={sub}")
        nm += f"|near_gene={'TRUE' if _near_gene(bs, be) else 'FALSE'}"
        return f"{result.chrom}\t{s0}\t{be}\t{nm}\t{n}\t+\n"

    def _overlaps_gene(bs: int, be: int) -> bool:
        if result.gene_start is None or result.gene_end is None:
            return False
        return blockbed.overlaps(bs - 1, be, result.gene_start, result.gene_end)

    # Unknown gene bounds count as near, matching summarize()'s window-wide fallback for `present`.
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
        # A one-site block that does not touch the gene is a single het call somewhere in a wide
        # window, i.e. noise. Keep a singleton only when it lands on the gene.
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
    p.add_argument("--trusted-sites", help="optional VCF/BED of trusted biallelic SNPs")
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
                   help="anchored bridging: join two blocks across a gap up to this many bp when "
                        "both have at least --bridge-min-sites sites (and --bridge-min-len bp). 0 or "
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
    # --- the caller's own QC metrics (most need `bcftools call`); same thresholds as
    #     plasgenomicsutils hard_qc_filter --caller bcftools ---
    p.add_argument("--no-call", dest="use_call", action="store_false",
                   help="skip `bcftools call` and pile up only. The QC thresholds below that read "
                        "INFO tags only `call` writes must then be 'none'; hetblock refuses to "
                        "run otherwise, rather than filtering nothing silently.")
    p.add_argument("--keep-indels", dest="skip_indels", action="store_false",
                   help="do not pass mpileup -I. Indels are discarded either way; -I is on by "
                        "default because it is faster.")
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
                   help="optional base-quality bias: drop |BQBZ| above this")
    p.add_argument("--max-mq0f", type=_opt_float, default=None,
                   help="optional: drop sites whose MQ0 read fraction exceeds this")
    p.add_argument("--sb-sor-hard", type=_opt_float, default=3.0,
                   help="strand bias as an effect size: drop if GATK StrandOddsRatio > this "
                        "(default 3, GATK's own cutoff; 'none' to switch off)")
    p.add_argument("--sb-phred-hard", type=_opt_float, default=None,
                   help="optional extra arm: drop if Fisher strand-bias Phred > this. Off by "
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
                   help="gene body start (1-based inclusive); drives `present` and the gene fields in the BED name. "
                        "Falls back to the gene_start column of --call-regions when --gene is given.")
    p.add_argument("--gene-end", type=int,
                   help="gene body end (1-based inclusive); see --gene-start")
    p.add_argument("--present-gene-flank", type=int, default=2000,
                   help="a qualifying block counts toward `present` only if it reaches the gene body "
                        "+/- this many bp; blocks further out are still reported, with near_gene=FALSE")
    p.add_argument("--require-monoclonal", action="store_true",
                   help="force present=False when --monoclonal False (do not call het duplications "
                        "in polyclonal samples)")
    args = p.parse_args(argv)

    chrom, start, end = _resolve_region(args)
    if (args.gene_start is None) != (args.gene_end is None):
        raise SystemExit("--gene-start and --gene-end must be given together")
    gene_start, gene_end = args.gene_start, args.gene_end
    # --call-regions carries the gene body; use it when the bounds weren't passed explicitly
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
        # Polyclonal: ~0.5-VAF sites are mixed strains, not duplicated copies. Record the reason and
        # (if requested) drop present; the BED writer excludes the sample either way.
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
