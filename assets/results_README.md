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
| `delbreak/` | hrp2/hrp3 deletion breakpoints | `delbreak.tsv` (one row per sample × gene: `deletion_present`, `deletion_type`, `breakpoint_region`) — integrate's deletion line, published so a results dir can be re-integrated without the BAMs |
| `delbreak/` | hrp2/hrp3 deletions | folded into `integrate/` (mechanism-driven, not published standalone) |
| `delly/` | structural variants (optional) | `delly_summary.tsv`, `delly_recurrent.tsv`, `delly_svs.tsv`, `delly_translocations.tsv`, `delly_events.tsv`; `vcf/` (per-sample `*.delly.vcf.gz` + `.tbi`) |
| `blocks/` | — | one BED6 track per line on a common coordinate system: `gcnv/gcnv_blocks.bed`, `het/het_blocks.bed`, `naivecov/naivecov_blocks.bed`, `delly/delly_blocks.bed` (intersect/plot together). See the score note below. |

**BED6 `score` column (column 5) — NOT capped at the usual 1000.** Each track's score is the raw
supporting metric (so it can exceed 1000; strict BED tools may object). The same number is also
labelled in the `name` column (column 4) so its meaning is always explicit:

| track | score = | name carries |
|---|---|---|
| `blocks/gcnv/gcnv_blocks.bed` | segment quality score (QS) | `sample\|CN<n>\|<dup\|del>\|QS<raw>` |
| `blocks/het/het_blocks.bed` | number of het sites in the block | `sample\|gene\|present\|nsites<N>\|covers_gene=<TRUE\|FALSE\|NA>` — **one row per qualifying block**, so a sample with two divergence blocks separated by a stretch of identical sequence contributes two rows (`nsites`/`covers_gene` differ per row). The status field is `present` when the block reaches the gene body (± `het_present_gene_flank`) and `off_gene` when it cleared every threshold but sits elsewhere in the wide call window — `grep '|present|'` is the gene-level set. `covers_gene` is the naivecov rule: dup = block encompasses the gene body, del = block overlaps it, `NA` = no block or no gene bounds. Note a het block's edges are its first and last divergent SNP, so containment needs divergent sites on *both* flanks of the gene — `FALSE` here does not mean the duplication misses the gene. |
| `blocks/naivecov/naivecov_blocks.bed` | number of windows in the block | `sample\|gene\|<call>\|<tier>\|nwin<N>` |
| `blocks/delly/delly_blocks.bed` | supporting reads (PE + SR) | `sample\|<DEL\|DUP>\|PE<n>\|SR<n>` |

**hetblock is pre-filtered so `blocks/het/` holds only the calls that matter:** only **present**
blocks (divergence blocks that cleared the site-count / length / fold-enrichment thresholds, on a
non-polyclonal sample) go there. Blocks that were found but fell short go to
**`blocks/het_subthreshold/het_blocks.subthreshold.bed`**, with the reason in the name
(`subthreshold:few_sites` / `short_block` / `low_fold_enrich`). **Polyclonal samples are excluded
from both** (het VAF isn't interpretable when ~0.5-VAF sites are mixed strains, not copies) — the
`hetblock/het_summary.tsv` still records them (`present`, `reason`, `monoclonal`).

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
