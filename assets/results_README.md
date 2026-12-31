# plasmowgscnv results

Output from [plasmowgscnv](https://github.com/EPPIcenter/plasmowgscnv), _Plasmodium falciparum_
copy-number calling. Some folders are missing if a line was turned off or does not apply.

- [Where to start](#where-to-start)
- [Reading calls.tsv](#reading-callstsv)
- [Reading evidence.tsv](#reading-evidencetsv)
- [Coordinates](#coordinates)
- [All files](#all-files)
- [blocks/: tracks for a genome browser](#blocks-tracks-for-a-genome-browser)
- [everted/: new tandem junctions](#everted-new-tandem-junctions)

## Where to start

1. **`WARNINGS`** lists samples that a line could not process, such as unreadable BAMs. Those samples are
   missing from that line's evidence.
2. **`integrate/calls.tsv`** has the final calls, one row per sample and gene.
3. **`integrate/evidence.tsv`** shows what each line saw, for any call you want to check.

A cautious first pass is to keep rows with `confidence` of `high` or `moderate`, and look at the
`_tentative` calls by hand.

## Reading calls.tsv

| column | meaning |
|---|---|
| `final_call` | `amplification`, `deletion`, `rearrangement`, a `_tentative` version of these, or `no_call` |
| `confidence` | `high`, `moderate` or `low` |
| `concordance_class` | the pattern of evidence behind the call (below) |
| `copy_estimate` | copies from read depth; 1 is normal. For `GCH1_promoter` it is an unrounded ratio |
| `amplification_type` | best guess at the structure, if known |
| `call_source` | every line that supported the call, joined with `+` |
| `n_supporting_lines` | how many lines are in `call_source`. Several can come from the same read depth |
| `coverage_qc` | sample quality: `pass`, `marginal`, `hyperamplified` or `hypoamplified` |
| `sample_median_dcr` | genome-wide median copy ratio behind `coverage_qc`; should be near 1 |
| `covscan_cn_est`, `covscan_qc` | covscan's own copy estimate and quality rating |

`no_call` means no call was made. It is not proof of a normal copy number. A `low` confidence `no_call`
often means the sample could not be assessed.

### Duplications

| `concordance_class` | meaning | `final_call` | usual confidence |
|---|---|---|---|
| `concordant_divergent_dup` | depth, het block and read pairs agree | `amplification` | high |
| `dup_identical_copies` | depth and read pairs; copies are identical | `amplification` | high |
| `dup_repeat_embedded_junction` | depth and het block; junction not seen | `amplification` | moderate |
| `transposition_dup` | depth, with a junction showing the copy is on another chromosome | `amplification` | moderate |
| `het_naivecov_faceaway_dup` | gCNV silent; het block, naivecov and read pairs agree | `amplification` | moderate |
| `het_naivecov_colocated_dup` | gCNV silent; het block and naivecov agree | `amplification` | low |
| `coverage_only` | depth only | `amplification_tentative` | low |
| `covscan_only` | no gCNV data; covscan sees a duplication | `amplification_tentative` | low or moderate |
| `faceaway_only` | read pairs only; may be an sWGA chimera | `amplification_tentative` | low |
| `no_evidence` | nothing seen | `no_call` | |

Poor coverage, or covscan seeing no duplication, can lower the confidence by one step.

### Deletions (`hrp2`, `hrp3`)

| `concordance_class` | meaning | `final_call` |
|---|---|---|
| `Chromosome 11 recombination`, `Chromosome 5 recombination`, `Telomere healing` | deletion with a confirmed breakpoint | `deletion` |
| `deletion_indeterminate` | depth is missing but no breakpoint was found; common with sWGA | `deletion_tentative` |
| `deletion_coverage_no_breakpoint` | a depth line suggests a deletion, without support | `no_call` |
| `no_deletion` | no sign of a deletion | `no_call` |

### `GCH1_promoter`

A 437 bp duplication, separate from duplication of the whole `gch1` gene.

| `concordance_class` | meaning | `final_call` |
|---|---|---|
| `microdup_tandem_junction` | reads cross the junction | `amplification` |
| `microdup_tentative` | weaker evidence | `amplification_tentative` |
| `microdup_ambiguous`, `microdup_uncallable` | could not be decided | `no_call` |
| `no_microdup` | not duplicated | `no_call` |

### `chr05_chr07_rearrangement`

Loss of the end of chr05 together with a duplicated end of chr07. Left out if the run used
`--run_delbreak_rrna false`.

| `concordance_class` | meaning | `final_call` |
|---|---|---|
| `rearrangement_duplication` | chr05 end lost, chr07 end duplicated | `rearrangement` |
| `rearrangement_duplication_no_cap` | the same, without the expected telomere repeats | `rearrangement` |
| `rearrangement_duplication_cap_unobservable` | the same, but sWGA would hide the repeats | `rearrangement` |
| `rearrangement_minimal_dup` | the chr07 duplication is too short to measure; rests on telomere repeats | `rearrangement` |
| `rearrangement_indeterminate` | chr05 end lost, chr07 unclear | `rearrangement_tentative` |
| `no_rearrangement`, `uncallable_provenance` | not found, or the BAM lacks the region | `no_call` |

## Reading evidence.tsv

One row per sample, gene and line. `call` is:

| `call` | meaning |
|---|---|
| `1` | supports the call |
| `0` | looked, no support |
| `-1` | some signal, below the cutoff |
| `NA` | could not be used, for example a het block in a mixed infection |

The names in `line` match those in `call_source`:

| name | line |
|---|---|
| `gcnv_hmm_segment` | gCNV segment |
| `dcr_amplicon_elevation` | gCNV depth raised across a known amplicon |
| `covscan_footprint_elevation`, `covscan_segment` | covscan's two results |
| `naive_dcr_block` | naivecov |
| `baf_het` | hetblock; `1` only if the block overlaps a depth call |
| `everted_pairs` | faceaway |
| `microdup_junction`, `microdup_depth` | microdup |
| `delbreak_coverage_pattern`, `delbreak_breakpoint` | `hrp2`/`hrp3` deletion depth and breakpoint |
| `delbreak_chr5_transposition` | `mdr1` copied to chr13 |
| `hetblock_chr11_divergence`, `covscan_chr11_elevation` | chr11 duplication that supports an `hrp3` deletion |
| `delbreak_rrna_chr05_depletion`, `delbreak_rrna_chr07_duplication`, `tare1_telomere_healing` | chr05/chr07 rearrangement |
| `covscan_chr05_depletion`, `covscan_chr07_elevation`, `hetblock_chr07_divergence` | support for that rearrangement |

Two names appear only in `call_source`. `covscan_rescued_null` means covscan borrowed its reference samples
from a similar group. `delbreak_indeterminate` means a deletion pattern with no breakpoint.

## Coordinates

Coordinates in these results are **0-based, half-open**, like BED: `end - start` is the length. VCF files
are 1-based, as the format requires. Input files with `onebased` in their name are 1-based too.

## All files

| folder | main files |
|---|---|
| `integrate/` | `calls.tsv`, `evidence.tsv`, `breakpoints.tsv` (read pairs per known junction), `amplicon_scores.tsv` (how well depth fits each known amplicon), `cohort.delbreak.tsv` (deletions rescored by prep) |
| `gcnv/` | `combined_denoised_copy_ratios.tsv.gz` (copy ratio per bin, for plotting), `gcnv_status.tsv`, segment and interval VCFs per sample |
| `covscan/` | `covscan_loci.tsv`, `covscan_samples.tsv`, `covscan_track.tsv.gz` (for plotting), `covscan_discovered.tsv` and `covscan_discovered_carriers.tsv` (possible new loci; also copied to `integrate/`) |
| `naivecov/` | `naivecov_summary.tsv.gz`, `naivecov_windows.tsv.gz` |
| `faceaway/` | `faceaway.tsv`, `mate_landing.tsv` (where paired reads map) |
| `hetblock/` | `het_summary.tsv`, `het_sites.tsv.gz` |
| `fws/` | `fws.tsv`. With `--fws_meta_fnp`, also `fws_status.tsv` and `by_group/` |
| `microdup/` | `microdup.tsv` |
| `delbreak/` | `delbreak.tsv` (`hrp2`/`hrp3`), `delbreak_rrna.tsv` (chr05/chr07 rearrangement) |
| `everted/` | `everted_junctions.tsv`, `everted_confirm.tsv` |
| `delly/` | structural variants, if turned on |
| `blocks/` | BED tracks |
| `cluster/` | `cohort_manifest.tsv` (sample groups), if clustering ran |
| `gcnv_model/`, `gcnv_library/` | trained models, if you asked for them |
| `qc/`, `pipeline_info/` | input checks; run time and memory reports |

Notes:

- **`gcnv_status.tsv`** has a row for every sample. Anything other than `ok` was skipped by gCNV. With
  `--gcnv_build_library`, samples are counted twice, so there are two rows each.
- **`fws.tsv`** scored within populations adds `fws_basis` (`group`, or `pooled` if the sample had no
  group) and `fws_pooled`, the whole-cohort value for comparison.
- **`covscan_track.tsv.gz`** includes samples that failed QC. Check `covscan_qc` before trusting them.
- **`covscan_discovered.tsv`** is a list of leads, not calls. Start with carriers whose `carrier_z` is 6 or
  more.

Guides to [covscan](https://github.com/EPPIcenter/plasmowgscnv/blob/main/docs/COVSCAN.md),
[hetblock](https://github.com/EPPIcenter/plasmowgscnv/blob/main/docs/HETBLOCK_DETECTION.md),
[Delly](https://github.com/EPPIcenter/plasmowgscnv/blob/main/docs/DELLY.md) and the
[methods](https://github.com/EPPIcenter/plasmowgscnv/blob/main/docs/METHODS.md) are in the repository.

## blocks/: tracks for a genome browser

One BED file per line. The name column always starts with the same five fields:

```
sample | locus | type | overlaps_gene=TRUE/FALSE/NA | len=BP | more fields
```

- `locus` is the gene whose region the block falls in, or `outside_target`. A block in two regions is
  listed once for each.
- `type` is `dup`, `del` or `het_block`.
- `overlaps_gene` is `TRUE` if the block touches any part of the gene, and `NA` if that is unknown.

| track | contents | score column | more fields |
|---|---|---|---|
| `gcnv/` | gCNV segments with QS ≥ 400 | QS | `cn`, `qs`, `qa` |
| `gcnv_lowqual/` | the rest; mostly noise | QS | `cn`, `qs`, `qa` |
| `covscan/` | covscan segments near the called genes | \|z\| × 100, up to 1000 | `z`, `nwin` |
| `covscan_discovery/` | covscan segments elsewhere | \|z\| × 100, up to 1000 | `z`, `nwin` |
| `naivecov/` | naivecov blocks | windows | `nwin`, `novel`, `covers_gene` |
| `het/` | heterozygous blocks | sites | `nsites`, `near_gene` (within 2 kb) |
| `het_subthreshold/` | near misses; `subthreshold` gives the reason | sites | `nsites`, `near_gene` |
| `delly/` | trusted deletions and duplications | supporting reads | `pe`, `sr` |

- **Scores can exceed 1000**, which strict BED tools may reject.
- **`qs` rises with segment length**, so do not compare it between long and short segments.
- **`z` is negative for deletions.** Check `null_weight` in `covscan_samples.tsv` first: with few reference
  samples, a large z means little.
- **Mixed infections are left out of the het tracks**, but are in `hetblock/het_summary.tsv`.

## everted/: new tandem junctions

A search for tandem duplication junctions that are not in the known list. **These are leads, not calls,**
and do not affect `calls.tsv`.

To pick candidates from `everted_junctions.tsv`:

1. Keep rows with `discovery_call` of 1 and `novelty` of `novel`. Rows with 0 come from sWGA-like samples,
   where false junctions are common.
2. Check the sample. Be wary if `covscan_qc` is `noisy`, or if `n_novel_in_sample` is high.
3. Check the junction. `left_spread` and `right_spread` should be small, and `median_mapq` near 60.
4. Check `footprint_verdict` in `everted_confirm.tsv`, which asks whether depth agrees. `spike_not_plateau`
   and `locus_effect` argue against a real duplication.

`anchor_context` says what the two ends sit in, if a GFF was given with `--everted_gff_fnp`. Both ends in
one gene can be a repeat within the gene, or a real short duplication.
