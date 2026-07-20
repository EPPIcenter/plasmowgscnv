"""exclude.build_bed splits Core vs non-Core and converts 1-based -> BED."""

from pf_cnv import exclude

REGIONS = (
    "Pf3D7_01_v3\t1\t27336\tSubtelomericRepeat\n"
    "Pf3D7_01_v3\t92901\t457931\tCore\n"
    "Pf3D7_01_v3\t457932\t460311\tCentromere\n"
    "chr1\t1\t1000\tCore\n"  # human contig, must be droppable via --contigs
)


def _write(tmp_path):
    p = tmp_path / "regions.txt"
    p.write_text(REGIONS)
    return p


def test_whole_contig_rows_from_fai():
    lengths = {"Pf_M76611": 5967, "Pf3D7_API_v3": 34250, "Pf3D7_01_v3": 640851}
    rows = exclude.whole_contig_rows(["Pf_M76611", "Pf3D7_API_v3", "absent"], lengths)
    # circular organelles get full-length exclude rows; a contig absent from the .fai is skipped
    assert rows == [
        ("Pf_M76611", 0, 5967, "WholeContigExcluded"),
        ("Pf3D7_API_v3", 0, 34250, "WholeContigExcluded"),
    ]


def test_fai_lengths_parse(tmp_path):
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("Pf_M76611\t5967\t10\t60\t61\nPf3D7_API_v3\t34250\t20\t60\t61\n")
    assert exclude._fai_lengths(fai) == {"Pf_M76611": 5967, "Pf3D7_API_v3": 34250}


def test_core_mode_1based_to_bed(tmp_path):
    rows = exclude.build_bed(_write(tmp_path), "core")
    # Core rows only; start converted 92901 (1-based) -> 92900 (BED), end unchanged
    assert ("Pf3D7_01_v3", 92900, 457931, "Core") in rows
    assert all(cls == "Core" for *_, cls in rows)


def test_exclude_mode_is_complement(tmp_path):
    rows = exclude.build_bed(_write(tmp_path), "exclude")
    classes = {cls for *_, cls in rows}
    assert "Core" not in classes
    assert {"SubtelomericRepeat", "Centromere"} <= classes


def test_contig_restriction(tmp_path):
    rows = exclude.build_bed(_write(tmp_path), "core", contigs={"Pf3D7_01_v3"})
    assert all(chrom == "Pf3D7_01_v3" for chrom, *_ in rows)
