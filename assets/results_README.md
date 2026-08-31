# wgs_cnv_workflow — results

This directory holds the output of a `wgs_cnv_workflow` run (*P. falciparum* CNV calling). Which
sub-directories are present depends on which evidence lines were enabled (`--run_<x>`). See the
repository `docs/` (`RUN_MODES.md`, `METHODS.md`) for full detail.

## Start here — `integrate/`

The fused, human-readable call set. Four tidy tables:

| file | one row per | key columns |
|---|---|---|
| **`calls.tsv`** | sample × gene | `final_call`, `confidence`, `concordance_class`, `copy_estimate`, `amplification_type`, `call_source`, `coverage_qc` |
| **`evidence.tsv`** | sample × gene × evidence line | `line` (the method name — see below), `call` (1 fired / 0 against / NA), `value`, `detail` |
| **`breakpoints.tsv`** | sample × candidate junction | everted-read-pair (faceaway) `proportion`, `n_reads` |
| **`amplicon_scores.tsv`** | sample × candidate amplicon | `elevation_fraction`, `span_bp`, `rank` (per target gene) |

**Reading `calls.tsv`:**
- `final_call` ∈ {`amplification`, `amplification_tentative`, `deletion`, `no_call`} — kept
  deliberately simple. `copy_estimate` carries the dosage (the readout for tandem arrays like GCH1).
- `amplification_type` — a best-effort structural hint (e.g. the amplicon scorer's top structure)
  when one is determinable, else blank. It is often undeterminable or genuinely mixed (e.g. MDR1 can
  be a tandem duplication *and* a complex transposition onto chr13 at once), so it never overrides
  the simple `final_call`.
- `confidence` ∈ {high, moderate, low}; `concordance_class` names the evidence pattern (e.g.
  `concordant_divergent_dup`, `dup_identical_copies`, `coverage_only`).
- **het co-localization:** the heterozygosity line counts as dup evidence **only** when its
  divergence block overlaps a coverage-called dup region (the gCNV dup segment and/or a naivecov dup
  block covering the gene). A monoclonal het block that merely falls somewhere in the wide call
  window — not overlapping the coverage — is *not* counted; het never makes a call on its own.
  (`evidence.tsv`'s het line reports `colocated_with_coverage=` in its detail.)
- `copy_estimate` = integer copies from the region's denoised copy ratio (haploid ref: 1 = normal).
- `call_source` = a `+`-joined, **itemized** list of every detection method that fired, and
  `n_supporting_lines` is its count. The tokens (same names as `evidence.tsv`'s `line` column) are:
  `gcnv_hmm_segment` (GATK gCNV HMM segment call), `dcr_amplicon_elevation` (denoised-copy-ratio
  elevated over a curated amplicon structure), `baf_het` (allele-balance divergence block,
  co-located with coverage), `everted_pairs` (faceaway breakpoint reads), `naive_dcr_block`
  (naivecov ratio block), and for deletions `delbreak_coverage_pattern` / `delbreak_breakpoint`.
  Both `gcnv_hmm_segment` and `dcr_amplicon_elevation` are dCR-derived, so their agreement is two
  coverage detectors concurring rather than two fully independent lines — `confidence` reflects
  that (it's set by the concordance pattern, which counts coverage once), while `call_source` /
  `n_supporting_lines` are the transparent per-method tally.
- `coverage_qc` ∈ {pass, marginal, hyperamplified} — genome-wide median dCR; `hyperamplified`
  flags scattered sWGA/phi29 over-amplification and down-weights coverage-only calls.

## Per-line outputs

Every line reports **one cohort file per artifact** (a `sample` — and, for hetblock, `gene` —
column carries per-sample identity), so the output file-count stays flat no matter how many samples
are run. The only per-sample files that remain are VCFs, which each carry their own variants and so
cannot be merged.

| directory | line | contents |
|---|---|---|
| `gcnv/` | GATK gCNV coverage | **`combined_denoised_copy_ratios.tsv.gz`** = all samples' denoised-copy-ratio bins in one tidy long table (CONTIG, START, END, LINEAR_COPY_RATIO, sample); per-sample `*.intervals.vcf.gz`, `*.segments.vcf.gz` |
| `hetblock/` | allele-balance (BAF) | `het_summary.tsv` (one row per sample × region; the PRIMARY block in `block_start`/`block_end`, and every qualifying block in `n_blocks`/`blocks` as `start-end:nsites` `;`-joined), `het_sites.tsv.gz` (per-site detail) |
| `fws/` | monoclonality | `fws.tsv` (within-sample Fws; monoclonal ≥ 0.95) |
| `faceaway/` | breakpoint read pairs | `faceaway.tsv` (one row per sample × breakpoint), `mate_landing.tsv` (diagnostic) |
| `naivecov/` | coverage-ratio test | `naivecov_summary.tsv(.gz)`, windows |
| `covscan/` | model-free coverage scan | `covscan_loci.tsv` (one row per sample × gene: footprint aggregate + sliding-window `segment_call`, with covscan's own `covscan_qc` / `null_weight` / `null_source`), `covscan_segments.bed`, `covscan_samples.tsv`, `covscan_coverage_class.tsv`, `covscan_track.tsv.gz` (see below), and `covscan_discovered.tsv` (also copied into `integrate/`) |
| `delbreak/` | hrp2/hrp3 deletion breakpoints | `delbreak.tsv` (one row per sample × gene: `deletion_present`, `deletion_type`, `breakpoint_region`) — integrate's deletion line, published so a results dir can be re-integrated without the BAMs |
| `delbreak/` | hrp2/hrp3 deletions | folded into `integrate/` (mechanism-driven, not published standalone) |
| `delly/` | structural variants (optional) | `delly_summary.tsv`, `delly_status.tsv`, `delly_recurrent.tsv`, `delly_svs.tsv`, `delly_translocations.tsv`, `delly_events.tsv`; `vcf/` (per-sample `*.delly.vcf.gz` + `.tbi`) |
| `blocks/` | — | one BED6 track per line on a common coordinate system: `gcnv/gcnv_blocks.bed`, `het/het_blocks.bed`, `naivecov/naivecov_blocks.bed`, `delly/delly_blocks.bed` (intersect/plot together). See the score note below. |

**BED6 `score` column (column 5) — NOT capped at the usual 1000.** Each track's score is the raw
supporting metric (so it can exceed 1000; strict BED tools may object). The same number is also
labelled in the `name` column (column 4) so its meaning is always explicit:

| track | score = | name carries |
|---|---|---|
| `blocks/gcnv/gcnv_blocks.bed` | segment quality score (QS) | `sample\|CN<n>\|<dup\|del>\|QS<raw>` |
| `blocks/het/het_blocks.bed` | number of het sites in the block | `sample\|gene\|present\|nsites<N>\|covers_gene=<TRUE\|FALSE\|NA>` — **one row per qualifying block**, so a sample with two divergence blocks separated by a stretch of identical sequence contributes two rows (`nsites`/`covers_gene` differ per row). The status field is `present` when the block reaches the gene body (± `het_present_gene_flank`) and `off_gene` when it cleared every threshold but sits elsewhere in the wide call window — `grep '|present|'` is the gene-level set. `covers_gene` is the naivecov rule: dup = block encompasses the gene body, del = block overlaps it, `NA` = no block or no gene bounds. Note a het block's edges are its first and last divergent SNP, so containment needs divergent sites on *both* flanks of the gene — `FALSE` here does not mean the duplication misses the gene. |
| `blocks/naivecov/naivecov_blocks.bed` | number of windows in the block | `sample\|gene\|<call>\|<tier>\|nwin<N>` |
> **`delly_status.tsv` — read this before concluding Delly found nothing for a sample.** One row
> per sample, always: `ok`, or `no_call_timeout` when that sample exceeded `--delly_timeout`
> (default 3h). Delly's clustering scales with the number of anomalous read pairs and sWGA/phi29
> libraries carry millions, so a pathological sample is bounded and reported rather than left to
> jam the run. A timed-out sample produces no VCF and no summary row — this file is the only place
> it appears, and it means "no call was attempted", not "no SVs found".

| `blocks/delly/delly_blocks.bed` | supporting reads (PE + SR) | `sample\|<DEL\|DUP>\|PE<n>\|SR<n>` |

**hetblock is pre-filtered so `blocks/het/` holds only the calls that matter:** only **present**
blocks (divergence blocks that cleared the site-count / length / fold-enrichment thresholds, on a
non-polyclonal sample) go there. Blocks that were found but fell short go to
**`blocks/het_subthreshold/het_blocks.subthreshold.bed`**, with the reason in the name
(`subthreshold:few_sites` / `short_block` / `low_fold_enrich`). **Polyclonal samples are excluded
from both** (het VAF isn't interpretable when ~0.5-VAF sites are mixed strains, not copies) — the
`hetblock/het_summary.tsv` still records them (`present`, `reason`, `monoclonal`).

### `covscan/` — the model-free coverage line

covscan scans small fixed windows against a per-prep-group null, so it needs no trained model and
contributes the same three things gCNV does: per-sample QC, a per-locus score, and de-novo
segments. It **self-reports its reliability** — a sample whose group could not build a solid null
is `covscan_qc` `noisy` or carries a low `null_weight`, and integrate then treats it as
*abstaining*, which is not the same as disagreeing. Its verdicts reach `call_source` as
`covscan_footprint_elevation` (the footprint aggregate) and `covscan_segment` (the sliding-window
call), mirroring gCNV's own pair.

- **Artifact blacklist.** `covscan_discovered.tsv` candidates overlapping
  `assets/covscan_artifact_blacklist.bed` are **dropped**, with the reason logged to stderr and
  available in the `artifact_blacklist` column under `--covscan_keep_blacklisted`. The blacklist
  holds loci recurring in ≥3 of 4 independent cohorts at a stable carrier fraction, **restricted to
  subtelomeric variant-family clusters** (var/rifin/stevor/PHIST). On the control cohort this
  removes 11 of 40 candidates while every known locus survives.

  The restriction is deliberate. Cross-cohort stability cannot separate a mapping artifact from a
  globally common polymorphism — both hold their frequency — and breakpoint spread cannot either
  (artifacts have the *tightest* bounds, since they sit at a fixed reference position). So loci
  carrying named, biologically real genes are exempted by hand in
  `assets/covscan_blacklist_curated_exclusions.bed`: currently CLAG3.1/3.2 and MSRP1/MSP7/RH6/RH2b.
  *P. falciparum* is CNV-rich and dimorphic — for antigens like MSP1 an entire morphotype does not
  map to 3D7 — so apparent coverage loss can be real biology, and those candidates are reported for
  you to judge rather than filtered away. Signal strength is **not** an artifact test, and
  `n_paralog_genes` stays a hint, never a filter.
- **`covscan_loci.tsv`** — one row per sample × gene. `call` is the footprint aggregate,
  `segment_call` the independent sliding-window verdict; `ambiguous` means covscan could not
  separate the event from its background and **blocks** rather than abstains.
- **Small-cohort rescue** (on by default). covscan builds its null from the run's own samples —
  unlike gCNV, which can case-call against a panel-of-normals trained elsewhere — so a small prep
  group is penalised twice: too few reference samples, and, because references are chosen on
  dispersion rather than CNV status, a reference set that may be mostly *carriers*. A group with
  fewer than `covscan_ref_min_n` references therefore borrows the references of the most similar
  well-powered group. `null_source` names the donor and the centroid correlation
  (`rescued:cohort7:r=0.82`), `null_quality` reads `rescued`, and **`z_own` keeps that group's
  own-null score beside the rescued `z`** so you can see exactly what borrowing changed. The borrow
  is one-directional — the donor's own null never sees the recipient's samples — and the rescued
  `null_weight` is capped below a native full null. In `integrate/` these calls carry a
  `covscan_rescued_null` token in `call_source`. Disable with `--covscan_rescue_small false`.

  When a small group finds **no** similar donor, `null_source` reads `own:no_donor` — its samples
  are uncallable, not negative. Forcing a dissimilar donor was measured across three cohorts on
  seven such groups and bought **one extra true positive for thirty-four false ones**. Note their
  own null is frequently not wrong (one scored 2 of 3 known carriers at zero false positives); what
  keeps them out is the admission weight. They remain in `covscan_track.tsv.gz` for review.
- **`covscan_track.tsv.gz`** — the per-window analogue of gCNV's `combined_denoised_copy_ratios`:
  `sample, cohort, covscan_qc, chrom, start, end, cr, l2r, l2r_smooth, z_win`. **Every sample is in
  it, including the ones covscan refuses to call** — the QC gate blocks calling, not looking, so a
  reviewer can still see what coverage does at a locus in an excluded sample (expect to see it in
  roughly a third of them: their signal is attenuated, not merely noisier). `cr` is normalised to the
  *reference samples' level at that window*, so 1.0 is one copy everywhere (haploid) and a region
  of poor mappability does not plot as a deletion. `l2r_smooth` is what the eye wants on a plot and
  `z_win` says how far the window sits from the cohort — together they show both what was **called**
  and what merely **leaned**, which the segment BED cannot by construction. Scoped to the call
  regions ± `covscan_fine_pad` by default; `--covscan_emit_track_bed_fnp` names other regions and
  `--covscan_emit_track_genome true` takes the whole scanned genome (that is samples × windows
  rows — 77M at 1,872 samples / 500 bp).
- **`covscan_discovered_carriers.tsv`** — one row per (candidate, carrier): `carrier_z` and
  `carrier_cr` for that sample over that candidate. The carrier list is only ~60% precise, and the
  two groups are **not** interleaved — carrier strength separates true from false at AUC 0.73–0.86
  (`carrier_z`) and up to 0.95 (`carrier_cr`, at CRT). So filter the carrier list here rather than
  by tightening the scan: a flat `carrier_z >= 6` lifts carrier PPV by ~10 points at 76–98% recall
  across CRT, hrp3, MDR1 and plasmepsin2. Copy ratio is **directional** — a deletion carrier is
  strong when `carrier_cr` is *low*.
- **`covscan_discovered.tsv`** — cohort-level de-novo candidates, ranked. Not consumed by integrate
  (it is a report, not a per-sample evidence line) but copied into `integrate/` because that is
  where "what else did we find" gets looked for. `gene_body` lists genes the candidate **actually
  overlaps**; `footprint_id` / `footprint_captured` are separate, because a catalogued footprint
  span can sit tens of kb from its own gene. Rank on `peak_recurrence` with `bound_concordance`
  (breakpoint agreement across carriers) and `carrier_fraction`; `carrier_z_median` /
  `carrier_cr_median` summarise the carrier table above. `n_paralog_genes` is the artifact hint —
  paralogous sequence is where a coverage scan mis-maps, and across four cohorts **48% of novel
  candidates overlap a paralog gene against 9% of the catalogued loci**. It annotates rather than
  filters, because a real event can sit beside a paralog.

  Two candidate-level cautions worth knowing when reading this file. Signal *strength* does not
  distinguish a real locus from an artifact — the strongest candidates in the control cohort are
  novel deletions scoring well above MDR1. What does distinguish them is **recurrence across
  independent cohorts**: two deletion candidates (`Pf3D7_14_v3:3,132,589-3,148,589` and
  `Pf3D7_03_v3:122,630-138,130`) appear in all four cohorts at the same 14–21% carrier fraction
  despite different populations and library preps, which is the signature of reference mis-mapping
  rather than a segregating polymorphism. Both overlap paralog genes.

## Model artifacts (mode-dependent)

| directory | produced by |
|---|---|
| `gcnv_model/` | TRAIN mode — the published panel-of-normals model (reuse via `--gcnv_model_dir`) |
| `gcnv_library/` | BUILD LIBRARY mode — per-cluster models + `cluster_centroids.tsv` (reuse via `--gcnv_model_library`) |
| `cluster/` | de-novo clustering / library-match manifest (`cohort_manifest.tsv` / `matched_manifest.tsv`) |

## Run metadata

`pipeline_info/` — Nextflow `report`, `timeline`, and `trace` files (resource use, timings, per-task
status). `qc/` — input checks (e.g. `bpcheck.log`).

---
*Generated by wgs_cnv_workflow. Absolute coordinates are 0-based BED / 1-based VCF as per each file's
convention. Copy number is on the haploid asexual-blood-stage reference (1 = normal).*
