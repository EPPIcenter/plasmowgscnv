"""Delly summary: VCF parsing, the 'trusted' bar, the sWGA-artifact flag, and cohort recurrence."""

import argparse

from pf_cnv.delly import Event, _parse_info, collate, parse_vcf, summarize

# A minimal Delly-style VCF: a clean translocation (BND, split-read supported), a phantom INV
# with no split reads (sWGA chimera signature), a LowQual DUP, and a well-supported DEL.
VCF = """\
##fileformat=VCFv4.2
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS
Pf3D7_07_v3\t400100\tBND00000001\tN\t<BND>\t60\tPASS\tPRECISE;SVTYPE=BND;CHR2=Pf3D7_11_v3;END=1950000;PE=12;SR=6;MAPQ=40;CT=3to5\tGT\t0/1
Pf3D7_05_v3\t500000\tINV00000002\tN\t<INV>\t20\tPASS\tIMPRECISE;SVTYPE=INV;END=500390;PE=4;MAPQ=8;CT=3to3\tGT\t0/1
Pf3D7_07_v3\t401000\tDUP00000003\tN\t<DUP>\t15\tLowQual\tIMPRECISE;SVTYPE=DUP;END=421000;PE=3;MAPQ=6;CT=5to3\tGT\t0/1
Pf3D7_08_v3\t600000\tDEL00000004\tN\t<DEL>\t50\tPASS\tPRECISE;SVTYPE=DEL;END=610000;PE=8;SR=4;MAPQ=45;CT=3to5\tGT\t0/1
"""


def _write(path, text):
    path.write_text(text)
    return str(path)


def test_parse_info_and_flags():
    info = _parse_info("PRECISE;SVTYPE=BND;PE=12;SR=6")
    assert info["SVTYPE"] == "BND"
    assert info["PE"] == "12"
    assert "PRECISE" in info          # valueless flag present


def test_parse_vcf_reads_all_records(tmp_path):
    events = parse_vcf(_write(tmp_path / "s.vcf", VCF))
    assert len(events) == 4
    bnd = next(e for e in events if e.svtype == "BND")
    assert bnd.chr2 == "Pf3D7_11_v3" and bnd.sr == 6 and bnd.pe == 12 and bnd.precise


def test_trusted_requires_split_reads_and_pass():
    # PASS + SR>=2 + PE>=3 -> trusted
    good = Event("BND", "c", 1, "d", 2, "3to5", "PASS", pe=12, sr=6, mapq=40, srmapq=30, precise=True)
    assert good.is_trusted(min_sr=2, min_pe=3)
    # the phantom INV: PASS but no split read -> NOT trusted (the sWGA chimera guard)
    phantom = Event("INV", "c", 1, "c", 2, "3to3", "PASS", pe=4, sr=0, mapq=8, srmapq=0, precise=False)
    assert not phantom.is_trusted(min_sr=2, min_pe=3)
    # LowQual is never trusted regardless of support
    lowq = Event("DEL", "c", 1, "c", 2, "3to5", "LowQual", pe=20, sr=20, mapq=60, srmapq=60, precise=True)
    assert not lowq.is_trusted(min_sr=2, min_pe=3)


def _summarize(tmp_path, vcf_text, **overrides):
    vcf = _write(tmp_path / "s.vcf", vcf_text)
    ns = argparse.Namespace(
        sample="S", vcf=vcf, min_sr=2, min_pe=3,
        flag_inv_frac=0.20, flag_inv_floor=30, flag_max_inv=500, flag_max_pass=4000,
        out_summary=str(tmp_path / "sum.tsv"),
        out_events=str(tmp_path / "ev.tsv"),
        out_translocations=str(tmp_path / "tra.tsv"),
        out_svs=str(tmp_path / "svs.tsv"),
        out_bed=str(tmp_path / "cnv.bed"),
    )
    for k, v in overrides.items():
        setattr(ns, k, v)
    summarize(ns)
    return ns


def _read(path):
    lines = [ln.split("\t") for ln in open(path).read().splitlines()]
    return lines[0], lines[1:]


def test_summary_counts_and_trusted(tmp_path):
    ns = _summarize(tmp_path, VCF)
    header, rows = _read(ns.out_summary)
    row = dict(zip(header, rows[0]))
    assert row["pass"] == "3"                # BND + INV + DEL are PASS; DUP is LowQual
    assert row["pass_BND"] == "1"
    assert row["trusted_BND"] == "1"         # BND has SR=6
    assert row["trusted_INV"] == "0"         # phantom INV has SR=0
    assert row["swga_artifact_flag"] == "0"  # only 1 INV, well under threshold


def test_only_trusted_bnd_in_translocations(tmp_path):
    ns = _summarize(tmp_path, VCF)
    header, rows = _read(ns.out_translocations)
    assert len(rows) == 1
    assert rows[0][header.index("chrom2")] == "Pf3D7_11_v3"


def test_svs_table_has_trusted_intrachromosomal_only(tmp_path):
    # DEL is trusted (SR=4, PASS); DUP is LowQual; INV has SR=0; BND is inter-chromosomal ->
    # only the DEL lands in the SVs table, with its span.
    ns = _summarize(tmp_path, VCF)
    header, rows = _read(ns.out_svs)
    assert len(rows) == 1
    row = dict(zip(header, rows[0]))
    assert row["svtype"] == "DEL" and row["span"] == "10000"
    assert "BND" not in {r[header.index("svtype")] for r in rows}


def test_cnv_bed_is_trusted_del_dup_bed6(tmp_path):
    ns = _summarize(tmp_path, VCF)
    lines = [ln.split("\t") for ln in open(ns.out_bed).read().splitlines() if ln.strip()]
    # only the trusted DEL qualifies (DUP is LowQual); BED6, 0-based start, strand '+'
    assert len(lines) == 1
    chrom, start, end, name, score, strand = lines[0]
    # a symbolic <DEL> has a padding base at POS that is not part of the event, so the 0-based
    # half-open block is [POS, END) -- the start is POS itself, NOT POS-1.
    assert chrom == "Pf3D7_08_v3" and start == "600000" and end == "610000"
    # name = sample|SVTYPE|PE<n>|SR<n>; score = PE+SR (uncapped)
    toks = name.split("|")
    # shared schema: no call_regions passed, so the block is outside_target and the type is
    # lowercased into the shared dup/del vocabulary
    assert toks[0:4] == ["S", "outside_target", "del", "overlaps_gene=FALSE"]
    assert toks[4] == "len=10000" and toks[5] == "pe=8" and toks[6] == "sr=4"
    assert strand == "+"
    assert int(score) >= 0


def _many(svtype, n, start=100000):
    # n PASS records of one SVTYPE spread across positions (the phi29 INV flood signature)
    return [
        f"Pf3D7_07_v3\t{start + 500 * i}\t{svtype}{i}\tN\t<{svtype}>\t20\tPASS\tIMPRECISE;SVTYPE={svtype};END={start + 500 * i + 390};PE=4;MAPQ=8;CT=3to3\tGT\t0/1"
        for i in range(n)
    ]


def test_swga_flag_trips_on_inv_fraction(tmp_path):
    # 40 INV + 10 DEL -> INV fraction 80%, INV count over the small-N floor -> flagged by the
    # depth-robust fraction test, at DEFAULT thresholds (no override).
    header = VCF.splitlines()[:3]
    body = _many("INV", 40) + _many("DEL", 10, start=900000)
    ns = _summarize(tmp_path, "\n".join(header + body) + "\n")
    _h, rows = _read(ns.out_summary)
    row = dict(zip(_h, rows[0]))
    assert row["swga_artifact_flag"] == "1"
    assert "INV_frac" in row["flag_reason"]
    assert float(row["inv_frac"]) == 0.8


def test_divergent_del_rich_sample_not_flagged(tmp_path):
    # 200 real DELs + 10 INV (a divergent isolate) -> INV fraction ~5%, under threshold -> NOT
    # flagged, even though total events is high. Real divergence must not read as sWGA.
    header = VCF.splitlines()[:3]
    body = _many("DEL", 200) + _many("INV", 10, start=2000000)
    ns = _summarize(tmp_path, "\n".join(header + body) + "\n")
    _h, rows = _read(ns.out_summary)
    row = dict(zip(_h, rows[0]))
    assert row["swga_artifact_flag"] == "0"
    assert row["flag_reason"] == "ok"


def test_collate_recurrence_flags_shared_breakend(tmp_path):
    # Two samples share a trusted BND at the same locus -> recurrent at frac 0.5.
    ev_header = "sample\tsvtype\tchrom\tpos\tchr2\tend\tct\tfilter\tpe\tsr\tmapq\tsrmapq\tprecise\ttrusted"
    def ev_row(s):
        return f"{s}\tBND\tPf3D7_07_v3\t400100\tPf3D7_11_v3\t1950000\t3to5\tPASS\t12\t6\t40\t30\t1\t1"
    e1 = _write(tmp_path / "events_A.tsv", ev_header + "\n" + ev_row("A") + "\n")
    e2 = _write(tmp_path / "events_B.tsv", ev_header + "\n" + ev_row("B") + "\n")
    sum_header = "sample\ttotal\tpass\tswga_artifact_flag\tflag_reason"
    s1 = _write(tmp_path / "sum_A.tsv", sum_header + "\nA\t1\t1\t0\tok\n")
    s2 = _write(tmp_path / "sum_B.tsv", sum_header + "\nB\t1\t1\t0\tok\n")
    ns = argparse.Namespace(
        summaries=[s1, s2], events=[e1, e2], merge_pad=1000, max_recurrence_frac=0.5,
        out_summary=str(tmp_path / "cohort.tsv"), out_recurrent=str(tmp_path / "rec.tsv"),
    )
    collate(ns)
    rec = open(ns.out_recurrent).read().splitlines()
    # both breakends of the shared BND recur across 2/2 samples -> two recurrent loci
    assert any("Pf3D7_07_v3" in ln for ln in rec[1:])
    assert any("Pf3D7_11_v3" in ln for ln in rec[1:])
    cohort = open(ns.out_summary).read()
    assert "A" in cohort and "B" in cohort


def test_a_translocation_mate_position_comes_from_POS2_not_END(tmp_path):
    """For an intra-chromosomal event END is the far breakpoint, but for a BND Delly emits
    END = POS+1 and carries the mate coordinate in POS2. Reading END would report the right mate
    CHROMOSOME with the local POSITION -- a translocation silently landing in the wrong place, and
    undetectable by eye because the value is plausible."""
    vcf = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chrA\t100\tBND0\tT\t[chrB:5000[T\t60\tPASS\t"
        "SVTYPE=BND;END=101;CHR2=chrB;POS2=5000;PE=9;MAPQ=60;CT=5to5\n"
        "chrA\t200\tDEL0\tT\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=900;CHR2=chrA;PE=9;MAPQ=60;CT=3to5\n"
    )
    events = parse_vcf(_write(tmp_path / "bnd.vcf", vcf))
    bnd = next(e for e in events if e.svtype == "BND")
    dele = next(e for e in events if e.svtype == "DEL")
    assert (bnd.chr2, bnd.end) == ("chrB", 4999), "BND mate is POS2, reported 0-based"
    assert bnd.pos == 99, "a BND breakend IS the base at POS, so it converts POS-1"
    assert (dele.pos, dele.end) == (200, 900), (
        "a symbolic event's padding base at POS makes [POS, END) the 0-based half-open block, "
        "so both coordinates pass through unchanged")
