"""Summarise Delly structural-variant calls into a QC-aware, translocation-focused report.

Delly is an optional, secondary evidence line. On sWGA (phi29) data its discordant and split-read
signal is swamped by amplification chimeras, mostly false inversions (see docs/DELLY.md), so this
summary adds guardrails:

* restrict to Core (done upstream: ``delly -x`` on the non-Core regions BED);
* report event counts by SVTYPE, split by whether they pass the ``trusted`` bar, which includes
  split-read support;
* report translocations (BND) separately: they join two chromosomes, so a single local chimera
  cannot produce one the way it can an intra-chromosomal DUP or INV;
* flag a sample whose event counts look like a chimera flood, so its Delly calls can be discounted.

Coordinates: Delly's VCF is 1-based inclusive and everything reported here is 0-based half-open, like
the rest of the pipeline. ``parse_vcf`` does the conversion, so the TSVs and the BED agree.

Two subcommands:

  summarize   one sample's Delly VCF -> per-sample events TSV, translocations TSV, SVs TSV, CNV BED
              and a one-row summary TSV carrying the QC flag.
  collate     many per-sample summaries/events -> a cohort summary TSV plus a TSV of recurrent
              breakend loci (a breakend seen in many samples is likely a shared chimera or mapping
              artifact rather than a per-sample event).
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
        """PASS, with enough split reads (a precise junction) and paired-end support. Chimeric
        DUP/INV calls typically have no split read."""
        return self.is_pass and self.sr >= min_sr and self.pe >= min_pe


def _coords(svtype: str, pos: str, info: dict) -> dict:
    """VCF (1-based) -> 0-based half-open coordinates.

    The two SV shapes convert differently:

    * a symbolic event (<DEL>/<DUP>/<INV>/<INS>) has a padding base at POS that is not part of the
      event, so it spans 1-based [POS+1, END], which is 0-based half-open [POS, END). Both
      coordinates pass through unchanged.
    * a BND breakend is the base at POS, so it converts to POS-1. Its mate position is in POS2, not
      END: Delly sets END = POS+1 for a breakend, so END would pair the mate's chromosome with the
      local position.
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

    # QC flag for a chimera flood. The main test is the INV fraction of PASS calls, which does not
    # depend on depth, so a deeply sequenced or DUP-rich sample is not flagged for having more
    # events. The floor avoids flagging a small call set, and the raw INV and total-PASS limits catch
    # absolute floods.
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

    # per-event TSV: every record, annotated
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

    # translocations TSV: trusted BND only, both breakends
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

    # intra-chromosomal SVs TSV: trusted DEL/DUP/INV/INS with spans. On sWGA data these need the QC
    # flag above; BND is in the translocations table.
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

    # CNV BED6: trusted DEL/DUP only, written to the blocks/ tree beside the other block BEDs.
    # INV/INS are copy-neutral and appear only in the SVs TSV. Strand is always '+', and the file is
    # empty when nothing is trusted.
    regions = read_call_regions(args.call_regions) if getattr(args, "call_regions", None) else []
    with open(args.out_bed, "w") as fh:
        for e in events:
            if e.svtype in ("DEL", "DUP") and e.is_trusted(args.min_sr, args.min_pe):
                start0 = max(0, e.pos)              # already 0-based (converted in parse_vcf)
                # score = PE + SR supporting reads, uncapped, so it may exceed BED's 1000 maximum
                score = e.pe + e.sr
                # Shared block schema (pf_cnv.blockbed); svtype is lowercased to match its dup/del
                # vocabulary.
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
    # On sWGA, chimeras dominate intra-chromosomal DUP/INV, so only translocations are trusted; on
    # other libraries every trusted event type is.
    #
    # Two independent detectors feed this: covscan's coverage class and the INV-flood flag above.
    # Disagreement between them is recorded rather than resolved.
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
            # keyed on the coverage pattern, not a known protocol: an uneven library is unreliable
            # for intra-chromosomal SVs whatever caused it
            uneven = cov == "swga_like"
            # the flag alone also restricts scope, since a low-quality library can flood without sWGA
            scope = "translocations_only" if (uneven or flagged) else "all_sv_types"
            if cov == "unknown":
                agree = "no_coverage_label"
            elif uneven == flagged:
                agree = "agree"
            else:
                agree = "disagree_uneven_flag_clean" if uneven else "disagree_uniform_flag_flood"
            r.extend([cov, scope, agree])
        summ_header = summ_header + ["coverage_class", "trusted_scope", "detector_agreement"]

    # ---- cross-sample recurrence over trusted BND/INV breakends ----
    # A breakend that recurs across many samples is likely a shared chimera or collapsed-paralog
    # artifact. Bin each breakend to merge_pad and count the distinct samples hitting it.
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
                   help="flag if the INV fraction of PASS calls exceeds this (main test)")
    s.add_argument("--flag-inv-floor", type=int, default=30, dest="flag_inv_floor",
                   help="min PASS INV count before the INV-fraction test applies (small-N guard)")
    s.add_argument("--flag-max-inv", type=int, default=500, dest="flag_max_inv",
                   help="raw backstop: flag if PASS INV events exceed this")
    s.add_argument("--flag-max-pass", type=int, default=4000, dest="flag_max_pass",
                   help="raw backstop: flag if total PASS events exceed this")
    s.add_argument("--call-regions", dest="call_regions",
                   help="optional call_regions.onebased.tsv. Without it every block is reported as "
                        "`outside_target` with overlaps_gene=FALSE, so no block is linked to a "
                        "target locus")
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
                   help="optional sample<TAB>class TSV (e.g. covscan_coverage_class.tsv). Sets "
                        "trusted_scope: swga_like samples are restricted to translocations, because "
                        "chimeras swamp intra-chromosomal DUP/INV. Without it only the INV-flood "
                        "flag sets the scope")
    c.add_argument("--out-summary", required=True, dest="out_summary")
    c.add_argument("--out-recurrent", required=True, dest="out_recurrent")
    c.set_defaults(func=collate)

    args = p.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
