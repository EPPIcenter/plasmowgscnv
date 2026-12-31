# covscan: read depth without a trained model

covscan is a second read-depth line beside GATK gCNV. gCNV trains a model. covscan instead compares each
sample with well-behaved samples from the same prep. The two can fail in different ways, so agreement
between them is useful.

covscan mainly **supports or weakens** gCNV calls. It makes a call of its own, always tentative, only
when gCNV has no data for the sample. It also searches the genome for CNVs outside the known genes.

- [How it works](#how-it-works)
- [Is a sample usable?](#is-a-sample-usable)
- [Small groups](#small-groups)
- [New loci](#new-loci)
- [Plotting coverage](#plotting-coverage)
- [Outputs](#outputs)
- [Limits](#limits)
- [Main parameters](#main-parameters)

## How it works

1. **Measure depth** in 500 bp windows across the core genome.
2. **Normalise** each sample, and correct for GC content.
3. **Split samples by prep**, using the [cohort groups](RUN_MODES.md#cohorts-grouping-samples-by-library-prep).
   Groups under 20 samples are pooled.
4. **Pick reference samples** in each group: those with the least noisy coverage. Together they define
   normal.
5. **Score** every sample as a z-score, the distance from normal. The usual cutoff is 4, relaxed for
   noisier samples.

Each gene gets two independent results:

- **`call`**: average depth across the known duplicated or deleted region.
- **`segment_call`**: a scan for any raised or lowered stretch, ignoring known breakpoints.

`call` can be `ambiguous`: not clearly normal, and not clearly duplicated. It is then treated as missing.
`segment_call` can still count if the estimated copy number (`cn_est`) is at least 1.3.

## Is a sample usable?

covscan rates its own reliability, and `integrate` uses it only when both of these pass:

| column | meaning | needed |
|---|---|---|
| `covscan_qc` | how noisy the sample is | `pass` or `marginal` |
| `null_weight` | how many reference samples the group had, as a fraction of 100 | at least 0.8 |

A sample that fails is **unusable, not negative**. Do not loosen these to recover samples: noisy samples
have weak signals as well as false ones. They stay in the [coverage track](#plotting-coverage), so you
can still look at them.

## Small groups

A small group has few reference samples, and if a CNV is common, many of them may carry it. A group with
fewer than 50 references therefore borrows them from the most similar large group. This is on by default
(`--covscan_rescue_small false` turns it off).

- `null_source` shows where the references came from, e.g. `rescued:cohort7:r=0.82`.
- `z_own` keeps the score from the group's own references, beside the new `z`.
- `own:no_donor` means no group was similar enough, so the group kept its own references. Do not force a
  poor match by lowering `covscan_rescue_min_similarity`: it creates false calls.

If you know which samples have no CNVs, list them with `--gcnv_training_subset_fnp`. covscan prefers them
as references. This also switches gCNV to [TRAIN mode](RUN_MODES.md#train-train-on-known-normal-samples).

## New loci

covscan also looks for regions where several samples share a gain or loss. This is a list of leads. It
does not affect `calls.tsv`.

- `covscan_discovered.tsv`: one row per region.
- `covscan_discovered_carriers.tsv`: one row per region and sample. Join the two on `candidate_id`, which
  is `chrom:start-end:direction`.

To work through it:

1. **Keep samples with a strong signal.** Start with `carrier_z` of 6 or more. The unfiltered carrier list
   includes many false ones.
2. **Read `carrier_cr` by direction.** It is a copy ratio, so strong duplications are high and strong
   deletions are near 0.
3. **Be wary of similar genes.** `n_paralog_genes` counts genes in the region that belong to multi-copy
   families, where reads often map wrongly. It is a hint, not a filter.
4. **Compare cohorts.** A real polymorphism usually varies in frequency between populations. The same
   frequency everywhere suggests a mapping artifact. A strong signal alone does not rule one out.

**Known artifacts are removed**, using
[assets/covscan_artifact_blacklist.bed](../assets/covscan_artifact_blacklist.bed). These are subtelomeric
gene-family regions that recur across unrelated cohorts. To see them flagged instead, use
`--covscan_keep_blacklisted true`. Regions with genes that may truly vary, such as `CLAG3` and `RH2b`, are
[deliberately kept](../assets/covscan_blacklist_curated_exclusions.bed).

To rebuild the list, give the discovery table from each cohort:

```bash
python bin/build_covscan_blacklist.py \
  --discovered cohortA=resultsA/covscan/covscan_discovered.tsv \
  --discovered cohortB=resultsB/covscan/covscan_discovered.tsv \
  --out new_blacklist.bed
```

## Plotting coverage

`covscan_track.tsv.gz` has the depth of every sample in every window near the called genes, including
samples that failed QC:

```
sample  cohort  covscan_qc  chrom  start  end  cr  l2r  l2r_smooth  z_win
```

Plot `cr` (1 = one copy) or `l2r_smooth` (log2 scale, smoothed). For other regions, use
`--covscan_emit_track_bed_fnp regions.bed`. `--covscan_emit_track_genome true` writes the whole genome,
which is very large for big cohorts.

## Outputs

In `results/covscan/`:

| file | contents |
|---|---|
| `covscan_loci.tsv` | one row per sample and gene: both calls, z-scores, copy estimate, reliability |
| `covscan_samples.tsv` | one row per sample: noise, QC, reference use, coverage type |
| `covscan_segments.bed` | every raised or lowered segment |
| `covscan_coverage_class.tsv` | `uniform` or `swga_like` for each sample |
| `covscan_track.tsv.gz` | depth per window, for plotting |
| `covscan_discovered.tsv`, `covscan_discovered_carriers.tsv` | new loci and their carriers |

`coverage_class` describes how even the coverage is, not the lab method. Other uneven libraries can look
`swga_like`, and hybrid-capture libraries can look `uniform`.

## Limits

- **`hrp2` is unreliable**, because nearby subtelomeric coverage is noisy.
- **Small copy changes are missed**, such as a duplication in a minor clone.
- **Discovery can miss events** that are rare, or whose edges differ between samples. The known `crt`
  duplication can be missed this way, but the per-gene calls still see it.

## Main parameters

| parameter | default | |
|---|---|---|
| `covscan_window_size` | 500 | window size in bp |
| `covscan_z_call` | 4.0 | z-score cutoff |
| `covscan_gc_correct` | true | correct for GC content; needs `--genome_fnp` |
| `covscan_ref_max_disp` | 0.35 | most noise allowed in a reference sample |
| `covscan_qc_max_disp` | 0.45 | most noise allowed before a sample fails QC |
| `covscan_ref_min_n` | 50 | groups with fewer references borrow |
| `covscan_null_full_n` | 100 | references needed for a `null_weight` of 1 |
| `covscan_min_null_weight` | 0.8 | lowest `null_weight` that `integrate` accepts |
| `covscan_min_group_n` | 20 | smaller groups are pooled |
| `covscan_rescue_min_similarity` | 0.7 | how similar a group must be to lend references |
| `covscan_discover` | true | search for new loci |
| `covscan_discover_min_frac` | 0.05 | share of samples that must carry a new locus |
