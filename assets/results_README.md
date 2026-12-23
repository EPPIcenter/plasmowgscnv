# wgs_cnv_workflow — results

This directory holds the output of a `wgs_cnv_workflow` run (*P. falciparum* CNV calling). Which
sub-directories are present depends on which evidence lines were enabled (`--run_<x>`). See the
repository `docs/` (`RUN_MODES.md`, `METHODS.md`) for full detail.

## Read this first — `WARNINGS`

A single file at the top of this directory listing **every input or sample a line could not
process** — a BAM GATK cannot parse, a sample Delly timed out on, and so on. It is written on every
run, and a clean run says *"No issues detected"* rather than being empty, so an absent problem and
an unchecked one never look the same.

These are **not** call-quality flags — those live in `calls.tsv` (`confidence`, `coverage_qc`).
`WARNINGS` is for cases where a line could not run for a sample, which means that sample is
silently missing from that line's evidence unless you look, or where it had to fall back (a sample
with no population group, whose Fws was scored against the whole cohort). The per-line detail behind it stays in
`gcnv/gcnv_status.tsv`, `delly/delly_status.tsv`, etc., which carry a row for **every** sample.

## Coordinates — 0-based half-open, everywhere

**Every coordinate in this directory is 0-based half-open**, `[start, end)`, the BED convention.
That is deliberate: a covscan window, a gCNV bin, a het block, a naivecov block and a Delly
breakend all sit on the same axis, so joining them is a plain interval test with no per-file
conversion to remember.

Two consequences worth knowing:

- **Where a tool's native output is 1-based, we re-cut it** so it matches the rest. `gcnv/`'s
  `combined_denoised_copy_ratios.tsv.gz` has GATK's `START` shifted by one (its `END` was already
  correct), and `delly/`'s TSVs are converted from the VCF. Only the interval START moves: 1-based
  inclusive `[s, e]` covers the same bases as 0-based half-open `[s-1, e)`, so `end - start` is the
  true length. Files in a format that defines its own convention keep it — `*.vcf.gz` under
  `delly/vcf/` stays 1-based per the VCF spec, and every `*.bed` is 0-based half-open per BED.
- **Curated INPUT assets are a deliberate exception** and say so in their filename
  (`regions-20130225.onebased.txt`). They are transcribed from GFF/publication coordinates, where
  silently re-cutting at transcription time is exactly how an off-by-one gets in.

Results published by earlier versions of the pipeline were NOT uniform — several tables echoed
their source tool's convention — so do not mix coordinates across a run boundary without
re-deriving.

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
  `concordant_divergent_dup`, `dup_identical_copies`, `coverage_only`). `faceaway_only` means everted
  read pairs with no coverage or divergence support: `amplification_tentative`/low, as Pf8 would call
  it. Filter on this class to exclude possible sWGA chimeras.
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
| `gcnv/` | GATK gCNV coverage | **`gcnv_status.tsv`** = one row per sample per counting pass, always (`ok`, or `unparseable_bam` when GATK could not read that BAM — `grep -v ok` lists every input worth investigating; a sample listed there is ABSENT from the gCNV line, or from model training if only the training pass failed). **`combined_denoised_copy_ratios.tsv.gz`** = all samples' denoised-copy-ratio bins in one tidy long table (CONTIG, START, END, LINEAR_COPY_RATIO, sample); per-sample `*.intervals.vcf.gz`, `*.segments.vcf.gz` |
| `hetblock/` | allele-balance (BAF) | `het_summary.tsv` (one row per sample × region; the PRIMARY block in `block_start`/`block_end`, and every qualifying block in `n_blocks`/`blocks` as `start-end:nsites` `;`-joined), `het_sites.tsv.gz` (per-site detail) |
| `fws/` | monoclonality | `fws.tsv` (within-sample Fws; monoclonal ≥ `fws_monoclonal_threshold`, default 0.90). Run with `--fws_meta_fnp`, Fws is computed within population groups and the table gains `fws_group`, `fws_basis` (`group`, or `pooled` = scored against the whole cohort because the sample had no usable group) and `fws_pooled` (the whole-cohort value, for comparison); `by_group/<group>.fws.tsv` holds the same rows split by group, and `fws_status.tsv` flags samples with no group or a small one |
| `faceaway/` | breakpoint read pairs | `faceaway.tsv` (one row per sample × breakpoint), `mate_landing.tsv` (diagnostic) |
| `naivecov/` | coverage-ratio test | `naivecov_summary.tsv(.gz)`, windows |
| `covscan/` | model-free coverage scan | `covscan_loci.tsv` (one row per sample × gene: footprint aggregate + sliding-window `segment_call`, with covscan's own `covscan_qc` / `null_weight` / `null_source`), `covscan_segments.bed`, `covscan_samples.tsv`, `covscan_coverage_class.tsv`, `covscan_track.tsv.gz` (see below), and `covscan_discovered.tsv` (also copied into `integrate/`) |
| `delbreak/` | hrp2/hrp3 deletion breakpoints | `delbreak.tsv` (one row per sample × gene: `deletion_present`, `deletion_type`, `breakpoint_region`) — integrate's deletion line, published so a results dir can be re-integrated without the BAMs |
| `delly/` | structural variants (optional) | `delly_summary.tsv`, `delly_status.tsv`, `delly_recurrent.tsv`, `delly_svs.tsv`, `delly_translocations.tsv`, `delly_events.tsv.gz` (every record — the largest output, gzipped); `vcf/` (per-sample `*.delly.vcf.gz` + `.tbi`) |
| `everted/` | de-novo tandem-junction **discovery report** (never a call) | `everted_junctions.tsv` |
| `blocks/` | — | one BED6 track per line on a common coordinate system, **all sharing one name schema** (below): `gcnv/gcnv_blocks.bed`, `het/het_blocks.bed`, `naivecov/naivecov_blocks.bed`, `covscan/covscan_blocks.bed`, `covscan_discovery/covscan_discovery_blocks.bed`, `delly/delly_blocks.bed`, `gcnv_lowqual/gcnv_blocks.lowqual.bed` |

**BED6 `score` column (column 5) — NOT capped at the usual 1000.** Each track's score is the raw
supporting metric (so it can exceed 1000; strict BED tools may object). The same number is also
labelled in the `name` column (column 4) so its meaning is always explicit:

| track | score = |
|---|---|
| `blocks/gcnv/`, `blocks/gcnv_lowqual/` | segment quality score (QS) |
| `blocks/het/`, `blocks/het_subthreshold/` | number of het sites in the block |
| `blocks/naivecov/` | number of windows in the block |
| `blocks/covscan/`, `blocks/covscan_discovery/` | \|z\| × 100, capped at 1000 |
| `blocks/delly/` | supporting reads (PE + SR) |

The `name` column follows one schema across every track — see below.

### `everted/` — de-novo junction discovery (a REPORT, not a call)

`everted_junctions.tsv` lists tandem junctions found by clustering everted read pairs inside the
blocks the coverage lines already found. **Nothing here feeds `integrate/calls.tsv`** — it is
standalone, like Delly. Treat every row as a lead needing follow-up: there is no truth set for
novel boundaries, and scored against gCNV copy number this line reached only 16.7% recall on its
own (the curated `faceaway` line reaches 41.7%), so it is a tool for *locating and characterising*
a junction, not for deciding a sample carries one.

Each row carries the evidence it was found on, so it can be judged without re-running anything:

| column | meaning |
|---|---|
| `n_pairs` | coordinate-unique everted pairs supporting this junction |
| `span` | apparent amplicon size (right anchor − left anchor) |
| `left_spread` / `right_spread` | how tight each anchor is — a real junction is tight on **both** |
| `median_mapq` | 60 for a clean junction; a low value hints at repeat-driven mismapping |
| `block_everted_total` | every everted pair in that block — the background this was picked out of |
| `frac_block_everted` | this cluster's share of that background |
| `known_breakpoint` / `novelty` | catalogued row matched within `everted_known_tol` (3 kb), else `novel` |
| `anchor_context` | what the two anchors sit on: `same_gene` / `same_paralog_family` / `cross_gene` / `intergenic` / `unknown`. **Annotation only — it never rejects.** Needs `--everted_gff_fnp`; `unknown` without it |
| `covscan_qc` / `dispersion` | that sample's covscan library QC — **`coverage_class` alone does not catch hybrid capture** (see below) |
| `n_novel_in_sample` | how many novel junctions this sample contributed — two samples produced 89 of 171 in the 2,204-sample cohort, so an outlier is visible without being suppressed |
| (rejected rows) | not published; a cluster failing span / tightness / blacklist / **same-paralog-family** never reaches the table |
| `discovery_call` | 1 only for `coverage_class=uniform` libraries; see below |
| `coverage_class` / `status` | `swga_like` rows are reported with `discovery_call=0`, `status=swga_suppressed` |

> **sWGA rows are reported, not called.** Everted background is 2.4× higher on sWGA-like libraries
> (0.935% of clean reads vs 0.386%), so candidates from a covscan `swga_like` sample carry
> `discovery_call=0` rather than being hidden. Filter on `discovery_call=1` for the conservative
> set; read the `swga_suppressed` rows when you want everything.

> **Why a `novel` row is rare, and what killed the ones that were not.** Reads mismapping between
> two members of one multigene family produce a *textbook* everted cluster -- reciprocal, tight,
> high-count -- so count and tightness cannot separate them from a real junction, and neither can
> blacklist proximity (real Pf amplicons arise by NAHR at repeats and sit *closer* to blacklisted
> sequence, median 3 bp, than the artifacts do at 111 bp). What separates them is that a real
> tandem duplication joins two **arbitrary** points while paralog mismapping joins **family member
> to family member**. A junction whose two anchors both sit within `everted_paralog_win` of the
> same family in `paralog_genes.bed` is therefore rejected. On the 94-sample reference cohort this
> removed **10 of 10** novel candidates -- every one was chr07:521-577 kb with anchors on
> PfEMP1 <-> PfEMP1, rifin <-> rifin or RUF6 <-> RUF6 -- while keeping **11 of 11** junctions that
> match a curated boundary.

> **`coverage_class=uniform` does NOT mean the library is clean.** The sWGA gate keys on
> `coverage_class`, and a **hybrid-capture** library reads as `uniform`. In the 2,204-sample cohort
> the four `OHP*` capture samples were all `uniform` — yet all four were `covscan_qc=noisy` with
> dispersion ~0.79 against a cohort median of 0.159, and they produced **24.2 novel junctions per
> sample against 0.027 for ordinary samples, a ~900x enrichment**. They are still called (gating on
> QC would also drop ordinary noisy-but-real samples), so `covscan_qc` and `dispersion` ride along
> in the table: **check them before believing a novel junction.**

> **Triage with `anchor_context`, don't assume it is a filter.** On the 2,204-sample cohort 102 of
> 171 novel junctions had both anchors in one gene — usually an intragenic tandem repeat. But so did
> **5 junctions matching the curated `PfGCH1_promoter_dup_1`** (spans 1.3–2.4 kb): a duplication
> *shorter than a gene* is `same_gene` by construction, so rejecting on it would delete the whole
> short-dup class. It is therefore reported, not filtered. A reasonable first pass is
> `discovery_call=1 && novelty=novel && anchor_context=cross_gene && n_novel_in_sample<10`.

> **`everted_confirm.tsv` — the coverage verdict.** `EVERTED_CONFIRM` re-measures each candidate
> against the per-sample mosdepth coverage the same run produced, and writes `cr_in`,
> `cohort_pct`, `n_plateau`, `footprint_verdict` and the window `profile`. A duplication must be a
> **contiguous** elevation that is **unusual for the cohort** — `spike_not_plateau` is one hot
> window, `locus_effect` is elevation hundreds of samples share. On the 2,204-sample cohort this
> discounted 9 of 11 pass-quality candidates, including the two with the largest flank ratios.
> **Read this before chasing anything in `everted_junctions.tsv`.**

The intended use is **intersection with covscan's de-novo findings** (`covscan_discovered.tsv`) and
attention to `novelty=novel` rows that recur across samples. As a sanity check that the method
works, it independently re-discovers catalogued boundaries — on the 94-sample reference cohort it
recovered `PfGCH1_dup_2` in 8 samples and placed FCR3-UCSF's GCH1 junction within ~20 bp of
`PfGCH1_dup_10`.

> **`delly_status.tsv` — read this before concluding Delly found nothing for a sample.** One row
> per sample, always: `ok`, `no_call_timeout` when that sample exceeded `--delly_timeout`, or
> `no_call_insufficient_data` when Delly could not estimate insert-size parameters for that library
> (too few properly-paired reads — a shallow/badly-paired sample, not a run error)
> (default 3h). Delly's clustering scales with the number of anomalous read pairs and sWGA/phi29
> libraries carry millions, so a pathological sample is bounded and reported rather than left to
> jam the run. A timed-out sample produces no VCF and no summary row — this file is the only place
> it appears, and it means "no call was attempted", not "no SVs found".

### The `blocks/` name schema

Every line in every `blocks/*.bed` carries the **same first five `|`-separated tokens, in the same
order**, so you can split on `|` and read fields 1–5 without knowing which file you are in:

```
sample | locus | type | overlaps_gene=BOOL | len=BP | <module-specific extras…>
```

| field | meaning |
|---|---|
| `locus` | the target gene whose call window the block falls in, or `outside_target` |
| `type` | `dup`, `del` or `het_block` — one vocabulary across all lines |
| `overlaps_gene` | `TRUE` / `FALSE` / `NA`. Does the block touch the gene body at all? **Overlap, not "spans"** — a block starting halfway through a gene is still informative. `NA` means the gene's coordinates were unknown, which is not the same as missing it. |
| `len` | block length in bp |

A block matching two adjacent genes (plasmepsin2/plasmepsin3) is emitted **once per locus**, so
grouping by locus needs no special cases.

Module-specific extras follow, always `key=value`, and a module may add more than two where it has
something genuinely worth carrying:

| track | extras |
|---|---|
| `gcnv`, `gcnv_lowqual` | `cn=`, `qs=`, `qa=` |
| `naivecov` | `nwin=`, `novel=`, `covers_gene=` (its own stricter, call-type-asymmetric predicate) |
| `het`, `het_subthreshold` | `nsites=`, `subthreshold=<reason\|none>`, `near_gene=` (gene body ± 2 kb — `grep '\|near_gene=TRUE\|'` is the gene-level set) |
| `covscan`, `covscan_discovery` | `z=`, `nwin=` |
| `delly` | `pe=`, `sr=` |

### Reading the values — what the numbers actually mean

**`qs=` (gCNV) will mislead you if you read it as a quality score.** GATK defines it as the phred
probability that *at least one* bin agrees with the call — a weak claim that gets easier to satisfy
the longer the segment, so QS largely tracks length (`log10 QS` vs `log10 bins`, r = 0.61). QS 300
on a 40 kb segment is not better than QS 80 on 5 kb.

**`qa=`** is the strict counterpart (*all* bins agree). Reported, but it **calls nothing** — GATK
filters on QS alone, and so do we.

Because 96% of non-neutral gCNV segments fall below the calling bar, they are split into two tracks
rather than one overwhelming pile:

| track | contains |
|---|---|
| `blocks/gcnv/gcnv_blocks.bed` | `QS >= 400` — clears the bar the genotyper uses to admit a call |
| `blocks/gcnv_lowqual/gcnv_blocks.lowqual.bed` | everything else, ~95% of segments |

Low-QS segments are kept, not deleted — they are still real HMM output — but they no longer bury
the calls. Move the split with `--gcnv_block_qs_high`; `docs/METHODS.md` records where the 400 comes
from and what it was tested against.

One rule if you want one: ignore `gcnv_lowqual/` unless chasing something specific.

**The other tracks' numbers:**

- **`z=` (covscan)** — signed, in null standard deviations, so `z=-9.68` is a deletion and `z=9.17`
  a duplication of comparable strength. It is a distance from the *cohort's own* null, so it is
  only as meaningful as that null: check `null_weight` in `covscan_samples.tsv` first. On a small
  cohort the null is wide and unstable, and a large |z| does not mean a large event.
- **`nsites=` (het)** — divergent sites in the block. Sensitivity here is divergence-driven and
  bimodal: blocks are typically either well above 10 sites or at 1–3, with little between.
- **`pe=` / `sr=` (delly)** — paired-end and split-read support. Both being large does **not** make
  a call trustworthy on sWGA data: they measure the *quantity* of support, and phi29 chimeras
  supply plenty. Check `delly_summary.tsv`'s `swga_artifact_flag` before reading this track at all.
- **`cn=` (gcnv)** — integer copy number against a haploid reference, so `cn=1` is normal (and is
  not emitted), `cn=0` a deletion, `cn>=2` a duplication.

> **`het_subthreshold` drops single-site blocks that miss the gene.** One het call somewhere in a
> call window up to 500 kb wide is noise. A singleton landing *on* the gene is kept. The summary
> TSV's `reason` column remains the authoritative record of why a sample produced no block.


**hetblock is pre-filtered.** `blocks/het/` holds only blocks that cleared the site-count / length /
fold-enrichment thresholds; the near-misses go to `blocks/het_subthreshold/` with the reason in
`subthreshold=` (`few_sites`, `short_block`, `low_fold_enrich`). **Polyclonal samples are excluded
from both** — het VAF isn't interpretable when ~0.5-VAF sites are mixed strains rather than copies —
though `hetblock/het_summary.tsv` still records them.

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

  Loci with real genes are exempted by hand in
  `assets/covscan_blacklist_curated_exclusions.bed` (currently CLAG3.1/3.2 and MSRP1/MSP7/RH6/RH2b),
  because *P. falciparum* is CNV-rich and dimorphic and apparent coverage loss there can be real
  biology. Signal strength is **not** an artifact test, and `n_paralog_genes` is a hint, never a
  filter. `docs/COVSCAN.md` explains why the rule needs a manual override.
- **`covscan_loci.tsv`** — one row per sample × gene. `call` is the footprint aggregate,
  `segment_call` the independent sliding-window verdict; `ambiguous` means the footprint aggregate
  is neither clearly neutral nor at the level expected of a duplication. It silences the footprint
  line only, and the segment line still counts if `cn_est` is at least 1.3.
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
