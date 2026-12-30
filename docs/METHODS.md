# Methods

What each line does, and where its thresholds come from. Every value can be changed in
[conf/params/pf_cnv.config](../conf/params/pf_cnv.config).

- [Sources](#sources)
- [Regions called](#regions-called)
- [GATK gCNV](#gatk-gcnv)
- [covscan](#covscan)
- [naivecov](#naivecov)
- [faceaway](#faceaway)
- [hetblock and Fws](#hetblock-and-fws)
- [hrp2 and hrp3 deletions](#hrp2-and-hrp3-deletions)
- [chr05/chr07 rearrangement](#chr05chr07-rearrangement)
- [microdup](#microdup)
- [evertedscan](#evertedscan)
- [Integration](#integration)
- [References](#references)

## Sources

- **MalariaGEN Pf8.** The gCNV settings, the rules that turn gCNV output into calls, and faceaway
  counting are ported from
  [malariagen-pf8-cnv-calling](https://github.com/malariagen/malariagen-pf8-cnv-calling).
- **Hathaway, Kim _et al._ 2024.** The `hrp2`/`hrp3` deletion patterns.
- **This project.** covscan, hetblock, naivecov, microdup, evertedscan and the integration rules.

## Regions called

Coordinates are for 3D7 v3, 1-based and inclusive, from
[assets/call_regions.onebased.tsv](../assets/call_regions.onebased.tsv).

| gene | ID | chromosome | gene | region examined |
|---|---|---|---|---|
| `crt` | PF3D7_0709000 | `Pf3D7_07_v3` | 403,222–406,317 | 363,968–507,272 |
| `mdr1` | PF3D7_0523000 | `Pf3D7_05_v3` | 957,890–962,149 | 778,906–991,721 |
| `gch1` | PF3D7_1224000 | `Pf3D7_12_v3` | 974,372–975,541 | 927,743–988,465 |
| plasmepsin 2 | PF3D7_1408000 | `Pf3D7_14_v3` | 293,471–294,832 | 281,034–365,020 |
| plasmepsin 3 | PF3D7_1408100 | `Pf3D7_14_v3` | 297,468–298,823 | 281,034–365,020 |
| `hrp2` | PF3D7_0831800 | `Pf3D7_08_v3` | 1,374,236–1,375,299 | 1,369,236–1,380,299 |
| `hrp3` | PF3D7_1372200 | `Pf3D7_13_v3` | 2,840,727–2,841,703 | 2,835,727–2,846,703 |
| `k13` | PF3D7_1343700 | `Pf3D7_13_v3` | 1,724,816–1,726,997 | 1,475,906–1,975,906 |

Duplication regions span the known breakpoints plus a margin. `k13` has no known breakpoints, so its
region is the gene ± 250 kb, and only the depth and het lines can support a call there.

**To add a gene,** add a row to that file. Known breakpoints go in `breakpoints_tandem.onebased.tsv` or
`breakpoints_dtd.onebased.tsv`, and are checked at the start of every run. Re-run without `-resume`,
because a new region changes how gCNV is trained.

**Supporting regions** are in
[assets/extra_regions.onebased.tsv](../assets/extra_regions.onebased.tsv). These are places whose copy
number supports a call elsewhere. For example, the chr11 segment that is duplicated when `hrp3` is lost.
The `lines` column says which lines read each region.

## GATK gCNV

Read depth in 500 bp bins, modelled by GATK 4.5.0.0. Training uses 500 kb around each gene, core genome
only, with one model per cohort.

| setting | value | parameter |
|---|---|---|
| bin size | 500 bp | `gcnv_bin_length` |
| expected CNV length | 10,000 bp | `gcnv_model_cnv_coherence_length` |
| maximum copy number | 5 | `gcnv_model_max_copy_number` |
| normal copy number | 1 (haploid) | `gcnv_autosomal_ref_copy_number` |
| GC content kept | 0.125–0.9 | `filter_intervals_{minimum,maximum}_gc_content` |

There is a mappability filter, but it does nothing unless you supply a track with
`--gcnv_mappability_track_fnp`.

**From segments to a call.** A duplication needs a segment with copy number above 1, quality (QS) of at
least 400, and coverage of at least 75% of the region. Alternatively, depth can be raised across most of
a known amplicon (`amplicon_ef_min`, 0.6). A region is uncallable if it breaks into more than 8
segments, unless a confident duplication covers the gene, or if too little of the chromosome looks
single-copy.

**About QS.** QS is the confidence that _at least one_ bin agrees with the call, so it grows with segment
length. A high QS on a long segment is not better evidence than a lower one on a short segment. The 400
cutoff is MalariaGEN's. Lowering it (`genotype_qs_dup`, `genotype_qs_del`) finds more short events but
adds false calls, especially with sWGA.

**Sample quality** is the genome-wide median copy ratio, which should be near 1:

| `coverage_qc` | median copy ratio |
|---|---|
| `hypoamplified` | below 0.7 |
| `pass` | 0.7–1.15 |
| `marginal` | 1.15–1.3 |
| `hyperamplified` | 1.3 and above |

## covscan

A second depth line that needs no training. It compares each sample with well-behaved samples from the
same prep. See [COVSCAN.md](COVSCAN.md).

## naivecov

A simple check on the other depth lines. Depth in 1 kb windows is divided by the sample's median for
that chromosome, then by the cohort median for that window. Runs of windows at or above 1.5
(duplication) or at or below 0.5 (deletion), and at least 10 kb long, are reported.

If more than about half the cohort carries a CNV, the cohort median shifts and the ratio is no longer
reliable.

## faceaway

In a tandem duplication, read pairs that span the junction point away from each other. faceaway counts
these pairs at known breakpoints. A call needs at least **2.5%** of pairs facing away, from at least
**40 reads** (`faceaway_proportion_threshold`, `faceaway_min_reads`). For
duplication–triplication–inversion events, it counts pairs pointing the same way.

Mapping quality is not filtered by default, matching MalariaGEN. If sWGA chimeras are a problem, try
`--faceaway_min_mapq 20`. `faceaway/mate_landing.tsv` shows where the paired reads map: a real junction
gives one tight cluster, a chimera scatters.

## hetblock and Fws

hetblock looks for runs of heterozygous sites, which in a monoclonal haploid parasite mean two different
copies. See [HETBLOCK_DETECTION.md](HETBLOCK_DETECTION.md).

Fws comes from [plasgenomicsutils](https://github.com/nickjhathaway/plasgenomicsutils), using read depths
at the trusted SNPs. The regions being called are left out, because a duplication there would look like a
mixed infection. Samples with **Fws ≥ 0.90** count as monoclonal (`fws_monoclonal_threshold`).

## hrp2 and hrp3 deletions

Missing depth is not enough to call a deletion, because sWGA often drops these subtelomeric regions.
`delbreak` also needs evidence of how the deletion happened:

| gene | mechanism (`concordance_class`) | evidence, besides missing depth at the gene |
|---|---|---|
| `hrp3` | `Chromosome 11 recombination` | the matching chr11 segment is duplicated |
| `hrp3` | `Chromosome 5 recombination` | a chr05 segment containing `mdr1` is duplicated, with read pairs joining chr13 to chr05 |
| `hrp2`, `hrp3` | `Telomere healing` | telomere repeats (TARE1, `TT[CT]AGGG`) where depth drops |

- **No mechanism found:** the call is `deletion_tentative`. Support from covscan or hetblock on the chr11
  segment raises it from low to moderate confidence.
- **chr11 copies often match.** Most chr11 duplications carry identical copies, so a missing het block
  there means nothing.
- **sWGA hides the mechanism.** It weakens both the chr11 signal and the telomere repeats, so expect more
  tentative calls. The chr11 cutoff is relaxed for sWGA-like samples, and samples are rescored against
  others from the same prep.
- **Full-genome BAMs are required.** Otherwise the result is marked uncallable.

**Link to `mdr1`.** Chromosome 5 recombination puts an extra copy of `mdr1` on chr13. This is not a
tandem duplication, so faceaway cannot see it. If depth is raised at `mdr1` and `delbreak` finds this
junction, `mdr1` is called as `transposition_dup`.

## chr05/chr07 rearrangement

Optional: `--run_delbreak_rrna true`. Recombination between similar rRNA genes can delete the end of
chr05 and duplicate part of chr07. A call needs missing depth on chr05, plus either raised depth or
telomere repeats on chr07. When this line is on, the locus gets its own row in `calls.tsv`.

## microdup

Finds duplications too small for the depth lines. The only one listed at present is the 437 bp `gch1`
promoter duplication, reported as `GCH1_promoter` (regions in
[assets/microdup_regions.onebased.tsv](../assets/microdup_regions.onebased.tsv)).

It looks for reads that cross the junction, and for a sharp rise and fall in depth at the two edges. Both
are measured within a single sample, so it works even where most of the cohort carries the duplication.
Depth without junction reads gives `ambiguous`, because a duplication of the whole gene also raises it.

## evertedscan

Searches the regions flagged by the depth lines for tandem junctions that are not in the breakpoint list.
**It is a report, not a call.** Junctions between members of the same gene family are removed, because
reads from similar genes mimic them. The
[results guide](../assets/results_README.md#everted-new-tandem-junctions) explains how to read it.

## Integration

The main rules are in [From evidence to a call](README.md#from-evidence-to-a-call). In addition:

- **A het block counts only if it overlaps a depth call.** A block elsewhere in the region is ignored.
- **covscan counts only when it rates itself reliable:** `covscan_qc` of `pass` or `marginal`, and
  `null_weight` of at least 0.8. Otherwise it is treated as missing, not as disagreement.
- **Confidence drops one step** when:
  - a duplication supported by gCNV is in a `hyperamplified` sample;
  - a sample is `hypoamplified` and nothing but depth supports the call;
  - covscan was reliable and saw no duplication.

## References

- Hathaway, Kim _et al._ _eLife_ 2024. [doi:10.7554/eLife.93534](https://doi.org/10.7554/eLife.93534)
  (`hrp2`/`hrp3` deletions)
- Ravenhall _et al._ _Malaria Journal_ 2016.
  [doi:10.1186/s12936-016-1634-6](https://doi.org/10.1186/s12936-016-1634-6) (`gch1` promoter duplication)
- Nakamura _et al._ _Nucleic Acids Research_ 2011; 39(13):e90 (strand-specific sequencing errors)
- Vernick & McCutchan 1988 (TARE1 telomere repeat)
