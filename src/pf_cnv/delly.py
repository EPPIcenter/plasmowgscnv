"""Summarise Delly structural-variant calls into a QC-aware, translocation-focused report.

Delly is an OPTIONAL, secondary evidence line here. On sWGA (phi29) data its discordant /
split-read signal is swamped by amplification chimeras: on these BAMs ``delly -t DUP`` produced
a recurrent phantom ~70 kb CRT "duplication" with zero split reads, and ``delly -t ALL``
produced ~59,000 INV calls (~1 per 390 bp), 90% unpaired single junctions -- the phi29
inverted-chimera signature (see docs/README.md and the evidence truth table). So Delly is never
trusted on its own; this summary encodes the guardrails:

* restrict to Core (done upstream: ``delly -x`` on the non-Core regions BED);
* report event counts by SVTYPE, split by whether a split read (precise junction) supports them;
* foreground **translocations (BND)** -- inter-chromosomal, so they cannot arise from a single
  local phi29 chimera the way an intra-chromosomal DUP/INV can, and they survive sWGA better;
* **flag** a sample as likely sWGA-degraded when its event counts explode past a threshold --
  the point of the flag is that a user ignores Delly for such samples (as they would for any
  known-sWGA sample) rather than mistaking a chimera flood for real structure.

COORDINATES. Delly's VCF is 1-based inclusive; everything this module REPORTS is 0-based
half-open, matching every other coordinate the pipeline emits so the outputs cross-reference
directly. The conversion happens once, in ``parse_vcf``, so the TSVs and the BED agree.

Two subcommands:

  summarize   one sample's Delly VCF  -> per-sample events TSV, a translocations TSV, and a
              one-row summary TSV carrying the QC flag.
  collate     many per-sample summaries/events -> a cohort ``delly_summary.tsv`` plus a
              cohort trusted-translocations TSV with a cross-sample recurrence annotation
              (a breakend recurring across many samples is a shared chimera/mapping artifact,
              in the spirit of src/pf_cnv/pon.py, not a real per-sample event).
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

from pf_cnv import blockbed

# SVTYPEs Delly emits. BND = inter-chromosomal translocation breakend.
SV_TYPES = ("BND", "INV", "DUP", "DEL", "INS")


def _open_text(path: str | Path):
    """Open a plain or gzipped text file transparently."""
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_call_regions(fn):
    """call_regions.onebased.tsv -> [(gene, chrom, call_start, call_end, gene_start, gene_end)]."""
    out = []
    with _open_text(fn) as fh:
        ix = {k: i for i, k in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if not f or not f[0]:
                continue
            out.append((f[ix["gene"]], f[ix["chrom"]],
                        int(f[ix["call_start"]]), int(f[ix["call_end"]]),
                        int(f[ix["gene_start"]]), int(f[ix["gene_end"]])))
    return out


def _parse_info(info: str) -> dict[str, str]:
    """Parse a VCF INFO column into a dict; valueless keys (flags) map to '' (present)."""
    out: dict[str, str] = {}
    if info == ".":
        return out
    for field in info.split(";"):
        if not field:
            continue
        key, _, val = field.partition("=")
        out[key] = val
    return out


def _int(info: dict[str, str], key: str, default: int = 0) -> int:
    """Read an integer INFO field, tolerating absence / non-numeric values."""
    val = info.get(key)
    if val is None or val == "":
        return default
    try:
        return int(val)
    except ValueError:
        return default


class Event:
    """One Delly SV record, reduced to the fields the summary needs."""

    __slots__ = (
        "svtype", "chrom", "pos", "chr2", "end", "ct",
        "filt", "pe", "sr", "mapq", "srmapq", "precise",
    )

    def __init__(self, svtype, chrom, pos, chr2, end, ct, filt, pe, sr, mapq, srmapq, precise):
        self.svtype = svtype
        self.chrom = chrom
        self.pos = pos
        self.chr2 = chr2
        self.end = end
        self.ct = ct
        self.filt = filt
        self.pe = pe
        self.sr = sr
        self.mapq = mapq
        self.srmapq = srmapq
        self.precise = precise

    @property
    def is_pass(self) -> bool:
        return self.filt in ("PASS", ".")

    def is_trusted(self, min_sr: int, min_pe: int) -> bool:
        """A conservative "believe it" bar: PASS, split-read-supported (precise junction), and
        enough paired-end support. Split reads are the key discriminator -- the sWGA phantom
        DUP/INV floods carried SR=0 (no assembled junction)."""
        return self.is_pass and self.sr >= min_sr and self.pe >= min_pe


def _coords(svtype: str, pos: str, info: dict) -> dict:
    """VCF (1-based) -> the 0-based half-open coordinates this pipeline reports everywhere.

    The two SV shapes convert DIFFERENTLY, and using one rule for both is an off-by-one:

    * a SYMBOLIC event (<DEL>/<DUP>/<INV>/<INS>) has a padding base at POS that is NOT part of the
      event, so the event spans 1-based [POS+1, END] -- which is exactly 0-based half-open
      [POS, END). Both coordinates pass through unchanged, and ``end - pos`` is the true length.
    * a BND breakend IS the base at POS, so it converts the ordinary way, POS-1. Its mate lives in
      POS2, NOT in END: Delly sets END = POS+1 for a breakend (a point), so reading END yields the
      right mate CHROMOSOME with the LOCAL position -- a plausible-looking wrong number that no
      eyeball catches. The tell is pos2 == pos1+1 on every row.
    """
    p = int(pos) if pos.isdigit() else 0
    if svtype == "BND":
        return {"pos": max(0, p - 1), "end": max(0, _int(info, "POS2", 0) - 1)}
    return {"pos": p, "end": _int(info, "END", 0)}


def parse_vcf(path: str | Path) -> list[Event]:
    """Parse a (single-sample) Delly VCF/VCF.gz into Event rows."""
    events: list[Event] = []
    with _open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            col = line.rstrip("\n").split("\t")
            if len(col) < 8:
                continue
            chrom, pos, _id, _ref, _alt, _qual, filt, info_s = col[:8]
            info = _parse_info(info_s)
            svtype = info.get("SVTYPE", "NA")
            events.append(Event(
                svtype=svtype,
                chrom=chrom,
                chr2=info.get("CHR2", chrom),
                **_coords(svtype, pos, info),
                ct=info.get("CT", "NA"),
                filt=filt,
                pe=_int(info, "PE", 0),
                sr=_int(info, "SR", 0),
                mapq=_int(info, "MAPQ", 0),
                srmapq=_int(info, "SRMAPQ", 0),
                precise="PRECISE" in info,
            ))
    return events


# --------------------------------------------------------------------------- summarize

def summarize(args: argparse.Namespace) -> int:
    events = parse_vcf(args.vcf)

    def n(pred) -> int:
        return sum(1 for e in events if pred(e))

    total = len(events)
    n_pass = n(lambda e: e.is_pass)
    pass_by = {t: n(lambda e, t=t: e.is_pass and e.svtype == t) for t in SV_TYPES}
    trusted_by = {
        t: n(lambda e, t=t: e.svtype == t and e.is_trusted(args.min_sr, args.min_pe))
        for t in SV_TYPES
    }

    # QC flag: Delly is unreliable on a sample whose calls are dominated by the phi29 /
    # low-quality INV flood (~1 INV per few hundred bp of unpaired inverted chimeras). The
    # PRIMARY tripwire is the INV FRACTION of PASS calls, which is depth-independent -- on the
    # calibration set non-sWGA isolates (incl. a deeply-sequenced Pf3D7) sat at 1.7-6.6% INV,
    # while a floody library ran ~43%. Fraction (not raw count) so a deeply-sequenced clean
    # sample is not flagged for having more of everything, and a genuinely DUP-rich sample is
    # not flagged for its DUPs. A small-N floor avoids flagging a tiny call set, and raw INV /
    # total-PASS backstops catch absolute floods. All thresholds calibrated on the mixed set.
    inv = pass_by["INV"]
    inv_frac = inv / n_pass if n_pass else 0.0
    reasons: list[str] = []
    if inv >= args.flag_inv_floor and inv_frac > args.flag_inv_frac:
        reasons.append(f"INV_frac={inv_frac:.0%}>{args.flag_inv_frac:.0%}")
    if inv > args.flag_max_inv:
        reasons.append(f"pass_INV={inv}>{args.flag_max_inv}")
    if n_pass > args.flag_max_pass:
        reasons.append(f"pass_events={n_pass}>{args.flag_max_pass}")
    flagged = bool(reasons)
    flag_reason = ";".join(reasons) if reasons else "ok"

    # per-event TSV (every record, annotated) -- the audit trail
    ev_cols = ["sample", "svtype", "chrom", "pos", "chr2", "end", "ct",
               "filter", "pe", "sr", "mapq", "srmapq", "precise", "trusted"]
    with open(args.out_events, "w") as fh:
        fh.write("\t".join(ev_cols) + "\n")
        for e in events:
            fh.write("\t".join(str(x) for x in [
                args.sample, e.svtype, e.chrom, e.pos, e.chr2, e.end, e.ct,
                e.filt, e.pe, e.sr, e.mapq, e.srmapq, int(e.precise),
                int(e.is_trusted(args.min_sr, args.min_pe)),
            ]) + "\n")

    # translocations TSV (trusted BND only) -- the headline product on sWGA data (BND survives
    # amplification), both breakends
    with open(args.out_translocations, "w") as fh:
        fh.write("\t".join([
            "sample", "chrom1", "pos1", "chrom2", "pos2", "ct",
            "pe", "sr", "mapq", "srmapq", "filter",
        ]) + "\n")
        for e in events:
            if e.svtype == "BND" and e.is_trusted(args.min_sr, args.min_pe):
                fh.write("\t".join(str(x) for x in [
                    args.sample, e.chrom, e.pos, e.chr2, e.end, e.ct,
                    e.pe, e.sr, e.mapq, e.srmapq, e.filt,
                ]) + "\n")

    # intra-chromosomal SVs TSV (trusted DEL/DUP/INV/INS with spans) -- the general-purpose
    # product for NON-sWGA data, where these copy/orientation events are trustworthy too (they
    # are the ones the sWGA flag exists to discount). BND is excluded here -- it lives in the
    # translocations table above.
    intra = ("DEL", "DUP", "INV", "INS")
    with open(args.out_svs, "w") as fh:
        fh.write("\t".join([
            "sample", "svtype", "chrom", "start", "end", "span", "ct",
            "pe", "sr", "mapq", "srmapq", "filter",
        ]) + "\n")
        for e in events:
            if e.svtype in intra and e.is_trusted(args.min_sr, args.min_pe):
                span = e.end - e.pos if e.end >= e.pos else ""
                fh.write("\t".join(str(x) for x in [
                    args.sample, e.svtype, e.chrom, e.pos, e.end, span, e.ct,
                    e.pe, e.sr, e.mapq, e.srmapq, e.filt,
                ]) + "\n")

    # CNV BED6 (trusted DEL/DUP only) -- joins the blocks/ tree next to the naivecov/het/gCNV
    # block BEDs so the copy-number lines can be intersected. INV/INS are copy-neutral, so they
    # stay out of the CNV BED (they are in the SVs TSV). BED6 house convention: strand always '+',
    # empty file (no rows) when nothing trusted -- see the hetblock block-BED memory.
    regions = read_call_regions(args.call_regions) if getattr(args, "call_regions", None) else []
    with open(args.out_bed, "w") as fh:
        for e in events:
            if e.svtype in ("DEL", "DUP") and e.is_trusted(args.min_sr, args.min_pe):
                start0 = max(0, e.pos)              # already 0-based (converted in parse_vcf)
                # score = PE + SR supporting reads, UNCAPPED (may exceed BED's 1000 max on purpose);
                # both counts are labelled in the name so the score's meaning is explicit.
                score = e.pe + e.sr
                # Shared schema (pf_cnv.blockbed). Delly is standalone and never enters the truth
                # table, but its BED sits in the same blocks/ tree and carried NO locus and NO gene
                # relationship at all -- so a reader could not tell a DUP over MDR1 from one in a
                # subtelomeric repeat without a separate intersect. svtype is lowercased to join
                # the shared dup/del vocabulary.
                for row in blockbed.rows(args.sample, e.chrom, start0, e.end,
                                         e.svtype.lower(), regions,
                                         f"pe={e.pe}", f"sr={e.sr}", score):
                    fh.write("\t".join(str(x) for x in row) + "\n")

    # one-row per-sample summary
    sum_cols = (
        ["sample", "total", "pass"]
        + [f"pass_{t}" for t in SV_TYPES]
        + [f"trusted_{t}" for t in SV_TYPES]
        + ["inv_frac", "swga_artifact_flag", "flag_reason"]
    )
    with open(args.out_summary, "w") as fh:
        fh.write("\t".join(sum_cols) + "\n")
        fh.write("\t".join(str(x) for x in (
            [args.sample, total, n_pass]
            + [pass_by[t] for t in SV_TYPES]
            + [trusted_by[t] for t in SV_TYPES]
            + [f"{inv_frac:.3f}", int(flagged), flag_reason]
        )) + "\n")

    print(
        f"delly summarize {args.sample}: total={total} pass={n_pass} "
        f"trusted_BND={trusted_by['BND']} flag={flag_reason}",
        file=sys.stderr,
    )
    return 0


# --------------------------------------------------------------------------- collate

def _read_tsv(path: Path) -> tuple[list[str], list[list[str]]]:
    with path.open() as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    if not rows:
        return [], []
    return rows[0], rows[1:]


def collate(args: argparse.Namespace) -> int:
    # ---- merge the one-row summaries into a cohort table ----
    summ_header: list[str] = []
    summ_rows: list[list[str]] = []
    for p in sorted(args.summaries):
        header, rows = _read_tsv(Path(p))
        if not header:
            continue
        summ_header = summ_header or header
        summ_rows.extend(rows)
    summ_rows.sort(key=lambda r: r[0] if r else "")

    # ---- prep-aware trust scope -------------------------------------------------------------
    # Delly's signal differs fundamentally by library prep. On sWGA (phi29) the discordant/split
    # signal is swamped by inverted chimeras -- intra-chromosomal DUP/INV are dominated by
    # artefact -- while inter-chromosomal BND survive, because a single local chimera cannot
    # produce one. So on sWGA only translocations are trustworthy; on regular WGA the full
    # trusted-event set is.
    #
    # Two INDEPENDENT sWGA detectors feed this: the prep label (covscan's coverage-shape
    # autocorrelation) and this line's own INV-flood flag. They are derived from different data,
    # so their agreement is informative -- a disagreement is recorded rather than silently
    # resolved, since a floody NON-sWGA library trips the INV flag legitimately.
    cov_of: dict[str, str] = {}
    if getattr(args, "prep_manifest", None):
        with open(args.prep_manifest) as fh:
            first = fh.readline().rstrip("\n").split("\t")
            if len(first) >= 2 and first[0] != "sample":
                cov_of[first[0]] = first[1]
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 2:
                    cov_of[f[0]] = f[1]
    if summ_header:
        i_s = summ_header.index("sample")
        i_f = summ_header.index("swga_artifact_flag")
        for r in summ_rows:
            cov = cov_of.get(r[i_s], "unknown")
            flagged = r[i_f] == "1"
            # keyed on the coverage PHENOTYPE, not an asserted protocol: an uneven library is
            # untrustworthy for intra-chromosomal SV whether sWGA, hybrid capture or degradation
            # produced it
            uneven = cov == "swga_like"
            # the flag alone also restricts scope: a degraded library is untrustworthy whatever
            # its prep, which is why the flag was built to catch low-quality non-sWGA too
            scope = "translocations_only" if (uneven or flagged) else "all_sv_types"
            if cov == "unknown":
                agree = "no_coverage_label"
            elif uneven == flagged:
                agree = "agree"
            else:
                agree = "disagree_uneven_flag_clean" if uneven else "disagree_uniform_flag_flood"
            r.extend([cov, scope, agree])
        summ_header = summ_header + ["coverage_class", "trusted_scope", "detector_agreement"]

    # ---- cross-sample recurrence over trusted BND/INV breakends (pon-style) ----
    # A breakend locus that recurs across many samples is a shared chimera / collapsed-paralog
    # mapping artifact, not an independent per-sample translocation. Bin each breakend to
    # merge_pad and count the distinct samples hitting it.
    pad = max(1, args.merge_pad)
    locus_samples: dict[tuple[str, str, int], set[str]] = {}
    n_samples = 0
    seen_samples: set[str] = set()
    for p in sorted(args.events):
        header, rows = _read_tsv(Path(p))
        if not header:
            continue
        idx = {c: i for i, c in enumerate(header)}
        for r in rows:
            sample = r[idx["sample"]]
            seen_samples.add(sample)
            if r[idx["svtype"]] not in ("BND", "INV"):
                continue
            if r[idx["trusted"]] != "1":
                continue
            for chrom_key, pos_key in (("chrom", "pos"), ("chr2", "end")):
                chrom = r[idx[chrom_key]]
                try:
                    pos = int(r[idx[pos_key]])
                except (ValueError, KeyError):
                    continue
                key = (r[idx["svtype"]], chrom, pos // pad)
                locus_samples.setdefault(key, set()).add(sample)
    n_samples = len(seen_samples)

    recurrent_loci = {
        key for key, s in locus_samples.items()
        if n_samples > 0 and len(s) / n_samples >= args.max_recurrence_frac
    }

    # ---- write cohort summary ----
    with open(args.out_summary, "w") as fh:
        if summ_header:
            fh.write("\t".join(summ_header) + "\n")
            for r in summ_rows:
                fh.write("\t".join(r) + "\n")

    # ---- write recurrence table ----
    with open(args.out_recurrent, "w") as fh:
        fh.write("svtype\tchrom\tbin_start\tbin_end\tn_samples\tfrac\n")
        for (svtype, chrom, binid), s in sorted(locus_samples.items()):
            frac = len(s) / n_samples if n_samples else 0.0
            if (svtype, chrom, binid) in recurrent_loci:
                fh.write(f"{svtype}\t{chrom}\t{binid * pad}\t{(binid + 1) * pad}\t{len(s)}\t{frac:.3f}\n")

    n_flagged = sum(1 for r in summ_rows if summ_header and r[summ_header.index("swga_artifact_flag")] == "1")
    if summ_header and "trusted_scope" in summ_header:
        i_sc = summ_header.index("trusted_scope")
        i_ag = summ_header.index("detector_agreement")
        n_tx = sum(1 for r in summ_rows if r[i_sc] == "translocations_only")
        n_dis = sum(1 for r in summ_rows if r[i_ag].startswith("disagree"))
        print(f"delly collate: {n_tx}/{len(summ_rows)} samples restricted to translocations only"
              f"; {n_dis} prep/INV-flag disagreement(s)", file=sys.stderr)
    print(
        f"delly collate: {len(summ_rows)} samples ({n_flagged} flagged sWGA-artifact), "
        f"{len(recurrent_loci)} recurrent breakend loci "
        f"(>= {args.max_recurrence_frac:.0%} of {n_samples})",
        file=sys.stderr,
    )
    return 0


# --------------------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("summarize", help="summarise one sample's Delly VCF")
    s.add_argument("--sample", required=True)
    s.add_argument("--vcf", required=True, help="Delly VCF or VCF.gz (single sample)")
    s.add_argument("--min-sr", type=int, default=2, dest="min_sr",
                   help="min split-read support for a 'trusted' event (default 2)")
    s.add_argument("--min-pe", type=int, default=3, dest="min_pe",
                   help="min paired-end support for a 'trusted' event (default 3)")
    s.add_argument("--flag-inv-frac", type=float, default=0.20, dest="flag_inv_frac",
                   help="flag if INV fraction of PASS calls exceeds this (primary, depth-robust)")
    s.add_argument("--flag-inv-floor", type=int, default=30, dest="flag_inv_floor",
                   help="min PASS INV count before the INV-fraction test applies (small-N guard)")
    s.add_argument("--flag-max-inv", type=int, default=500, dest="flag_max_inv",
                   help="raw backstop: flag if PASS INV events exceed this")
    s.add_argument("--flag-max-pass", type=int, default=4000, dest="flag_max_pass",
                   help="raw backstop: flag if total PASS events exceed this")
    s.add_argument("--call-regions", dest="call_regions",
                   help="call_regions.onebased.tsv -- OPTIONAL. Without it every block reports as "
                        "`outside_target` with overlaps_gene=NA: honest, but far less useful than "
                        "naming the target locus each block lands in.")
    s.add_argument("--out-summary", required=True, dest="out_summary")
    s.add_argument("--out-events", required=True, dest="out_events")
    s.add_argument("--out-translocations", required=True, dest="out_translocations")
    s.add_argument("--out-svs", required=True, dest="out_svs",
                   help="trusted intra-chromosomal SVs (DEL/DUP/INV/INS) TSV")
    s.add_argument("--out-bed", required=True, dest="out_bed",
                   help="trusted DEL/DUP CNV BED6 for the blocks/ tree")
    s.set_defaults(func=summarize)

    c = sub.add_parser("collate", help="merge per-sample summaries + annotate recurrence")
    c.add_argument("--summaries", nargs="+", required=True, help="per-sample summary TSVs")
    c.add_argument("--events", nargs="+", required=True, help="per-sample events TSVs")
    c.add_argument("--merge-pad", type=int, default=1000, dest="merge_pad",
                   help="bin breakends to this many bp when testing recurrence")
    c.add_argument("--max-recurrence-frac", type=float, default=0.5, dest="max_recurrence_frac",
                   help="locus recurring in >= this frac of samples is a shared artifact")
    c.add_argument("--prep-manifest", dest="prep_manifest",
                   help="OPTIONAL sample<TAB>class TSV (e.g. covscan_coverage_class.tsv). Sets "
                        "trusted_scope: swga_like samples are restricted to translocations, because "
                        "phi29 chimeras swamp intra-chromosomal DUP/INV but cannot produce an "
                        "inter-chromosomal BND. Without it every sample is scoped by this line's "
                        "own INV-flood flag alone.")
    c.add_argument("--out-summary", required=True, dest="out_summary")
    c.add_argument("--out-recurrent", required=True, dest="out_recurrent")
    c.set_defaults(func=collate)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
