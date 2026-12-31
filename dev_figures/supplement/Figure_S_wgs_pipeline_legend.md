# Supplementary Figure S[X]. Overview of WGS copy number calling

**Legend (draft).** Overview of the method used to call copy number variants at drug-resistance
and diagnostic loci from whole-genome sequencing. **(A)** Reads aligned to the Pf3D7 genome are
grouped by library preparation and each sample's monoclonality is estimated (Fws). A tandem
duplication leaves three independent signatures: a step in read depth across its extent,
everted read pairs at its junction, and, where the two copies differ, a tract of heterozygous
SNPs in an otherwise haploid genome. **(B)** Seven evidence lines are computed independently for
every sample and locus: three from read depth (GATK gCNV, a model-free window scan, covscan, and a
naive coverage ratio, naivecov), three from read pairs and junctions (everted pairs at curated
breakpoints, faceaway; hrp2/hrp3 deletion patterns, delbreak; and sub-kilobase tandem
duplications, microdup), and one from allele balance (blocks of heterozygous SNPs, hetblock,
restricted to monoclonal samples). **(C)** Each line is filtered by its own quality criteria
before the lines are combined. A heterozygosity block counts only where it overlaps the
depth-based call. The pattern of depth, heterozygosity and read-pair support assigns a
concordance class, a call and a confidence. Confidence is then lowered on samples with
abnormal genome-wide coverage, unless a line that does not use coverage corroborates the call,
and where covscan could have seen a duplication but did not. Each sample and locus receives one call:
amplification, tentative amplification, deletion or no call, with a copy estimate and the list
of lines that supported it. **(D)** Novel blocks and junctions found by discovery scans, and
the optional Delly structural-variant line, are reported separately and do not contribute to calls.

Notes for the author, not part of the legend:

- Content follows `main.nf`, `src/pf_cnv/integrate.py` (`concordance()` and the confidence
  downgrades after it), `docs/README.md`, `docs/COVSCAN.md`, `docs/METHODS.md` and the defaults in
  `conf/params/pf_cnv.config` as of 2026-12-07.
- The truth table in C shows six of the eight duplication patterns. The two it leaves out,
  `het_naivecov_colocated_dup` and `het_naivecov_faceaway_dup`, cover the case where gCNV is
  silent and het overlaps a naivecov block instead. Also not shown: `transposition_dup` (a placed
  chr5→chr13 junction lifts a depth-only MDR1 call to moderate) and `covscan_only` (tentative,
  used only when gCNV has no data for the sample). The footnote mentions them only in general terms.
- "Per prep group" for gCNV and covscan means the cohort manifest, or the clustering output when
  `--run_cluster true`; with neither, every sample is one group.
- Discovery in D combines covscan's discovery pass with `evertedscan`. The `blocks/` BED
  tracks and the `WARNINGS` file were left out to save height.
- Files: `Figure_S_wgs_pipeline.svg` (editable vector), `.pdf` (vector), `.png` (2250 px wide,
  7.5 in at 300 dpi). Regenerate with `make_figure.py`; the export commands are in its docstring.
- Fonts are Helvetica with an Arial fallback. Colours are from the 8-colour palette: blue #2271B2,
  green #359B73, orange #E69F00, vermilion #D55E00.
