# Hetblock detection characteristics — limit of detection & VAF-threshold behaviour

The heterozygosity-block caller (`src/pf_cnv/hetblock.py`) detects duplications that carry
**divergent copies**: in a monoclonal haploid parasite, heterozygosity arises **only at sites where
the duplicated copies carry different alleles**. An **identical-copy duplication produces no
heterozygosity and is invisible to hetblock** (caught instead by the coverage/faceaway lines — the
`dup_identical_copies` concordance class). Where the copies do diverge, the minor-allele VAF depends
on copy number and how the alleles partition: **CN=2 divergent → ~0.5**; CN=3 → ~0.33 or ~0.67; and
higher/partial divergence shifts it further. This document reports (1) its **limit of detection** as a
function of read depth and minor-allele fraction, and (2) how the **`het_vaf_low`** threshold trades
sensitivity against false positives on real cohorts. Both were measured empirically; see *Methods*
at the end to reproduce.

The relevant defaults (`conf/params/pf_cnv.config`): `het_min_depth=20`, `het_min_alt_depth=5`,
`het_vaf_low=0.20` (VAF window `[0.20, 0.80]`, symmetric), `het_min_block_sites=5`,
`het_min_block_len=1000`, `het_min_fold_enrich=2.0`. Every pileup uses `--ignore-RG`
(see [[bcftools-mpileup-ignore-rg]]).

---

## 1. Limit of detection (depth × minor-allele fraction)

**Design.** Two genetically distinct clonal isolates (PfDd2, Pf7G8; Fws 0.99 / 0.96) were mixed in
silico at controlled ratios and piled up at 20 fixed-difference sites (Dd2 = ref, 7G8 = alt) over
chr7, at ~50× total depth, with hetblock's exact mpileup settings. The injected minor-allele
fraction is the 7G8 fraction, so the *observed* alt-VAF should track it.

| injected minor f | observed median VAF | median alt reads | ≥5 alt reads | **het-call** (0.2≤VAF≤0.8) |
|---|---|---|---|---|
| 1% | 0.036 | 1 | 0/20 | 0/20 |
| 2% | 0.038 | 2 | 0/20 | 0/20 |
| 3% | 0.050 | 3 | 0/20 | 0/20 |
| 5% | 0.058 | 3 | 4/20 | 0/20 |
| 7.5% | 0.077 | 4 | 7/20 | 0/20 |
| 10% | 0.111 | 5 | 13/20 | 1/20 |
| 15% | 0.137 | 7 | 15/20 | 4/20 |
| 20% | 0.186 | 10 | 20/20 | 9/20 |
| 30% | 0.273 | 18 | 20/20 | 18/20 |
| 50% | 0.453 | 40 | 20/20 | 20/20 |

**Three tiers of detection:**

1. **Raw minor-allele *presence* (bcftools sees ≥1 alt read): ~1–2%.** The minor allele is visible
   down to 1% and the observed VAF tracks the truth closely, but at the bottom it rests on a
   **~2–3% sequencing-error floor** (observed 0.036 VAF at a true 1% — indistinguishable from error).

2. **Confident per-site support (≥5 alt reads = `het_min_alt_depth`): depth-dependent, ~10% at 50×.**
   This floor is `min_alt_depth / depth`, so it **scales with coverage**:

   | read depth | ~minor-f for ≥5 alt reads |
   |---|---|
   | 30× | ~17% |
   | 50× | ~10% |
   | 100× | ~5% |
   | 300× | ~1.7% |

3. **A hetblock het *call* (`het_vaf_low=0.20` window): ~20–30% minor fraction — the binding
   constraint.** A minor allele below 20% yields VAF < 0.20 and is rejected *by design*. At 20% it is
   borderline (~half the sites, VAF straddling the edge); by 30% it is solid.

**Bottom line.** hetblock's het-detection LOD is **~20% minor-allele fraction**, set by the
`het_vaf_low` VAF window — **not** by depth or bcftools sensitivity (both of which reach ~1–2% given
enough coverage). This is the correct design for the task: at a divergent site a genuine duplication
gives VAF ~0.5 (CN=2 divergent copy), ~0.33/0.67 (CN=3), etc. — all comfortably inside the window —
while sub-20% signals (low-level contamination, mapping error, a minority co-infecting strain) are
deliberately excluded. (The LOD here is the *minor-allele* detection limit at a divergent site; it is
distinct from — and does not bound — an identical-copy duplication, which produces no het at all and
must be called by coverage/faceaway.)

---

## 2. `het_vaf_low` threshold sweep — sensitivity vs. false positives

**Design.** hetblock was run over the CRT call region for four cohorts and the block-present rate
tabulated across VAF thresholds: **POS** = 3 confident CRT-dup positives (truth set);
**FIELD_NEG** = 20 CRT-negative sWGA samples (noisy — the strict specificity test);
**LAB_NEG** = 28 monoclonal lab isolates (1S*/Pf*/-UCSF); **POLY** = 2 known-polyclonal isolates
(PfML01, PfTG01). "present" = a contiguous block of ≥5 het sites spanning ≥1 kb.

> **`present` is about the GENE (2026-08-30).** A call window is mostly not gene — plasmepsin2 is
> 1.4 kb of an 84 kb window (1.6%), MDR1 4.3 kb of 213 kb — so "a qualifying block exists in the window"
> let divergence anywhere set the flag: on the published cohorts it read 3 → 63 plasmepsin2 samples,
> every one of them off-gene. `present` now requires a qualifying block to reach the gene body ±
> `het_present_gene_flank` (2 kb). Off-gene blocks are still reported in `blocks/het/`, now carrying
> `near_gene=FALSE` (the BED moved to a shared schema — see `assets/results_README.md`), and
> `reason=off_gene` records the case in the summary. This never affected integrate —
> `het_colocated` already required coverage overlap — only the `present` column and the BED.

> **Multi-block note.** A sample can carry several qualifying divergence blocks — two divergent stretches separated by a span where the copies are identical (on the Uganda CRT amplicon: a gene-proximal block and a distal one, 4–13 kb apart). `present` means *at least one* run qualifies; `blocks` in `het_summary.tsv` lists them all, and `blocks/het/het_blocks.bed` carries one row each. `block_start`/`block_end` remain the primary (most-sites) qualifying block.

| `het_vaf_low` | POS (n=3) | FIELD_NEG sWGA (n=20) | LAB_NEG (n=28) | POLY (n=2)\* |
|---|---|---|---|---|
| 0.30 | **100%** | 0% | 0% | 100% |
| **0.25** | **100%** | **0%** | **0%** | 100% |
| **0.20** (default) | **100%** | **0%** | 7% | 100% |
| 0.15 | 100% | 0% | 18% | 100% |
| 0.10 | 100% | 5% | 29% | 100% |
| 0.05 | 100% | 15% | 61% | 100% |

\* POLY fire at every threshold because they genuinely *are* polyclonal; the pipeline excludes them
via the **Fws monoclonality gate** (hetblock is not interpreted for polyclonal samples), so they are
not integrated false positives.

### Where the Fws gate sits, and why 0.90 (2026-08-30)

`fws_monoclonal_threshold` was lowered **0.95 -> 0.90**. At 0.95 the gate was discarding textbook CRT
divergence blocks — 22-25 sites over 10.6 kb at median VAF 0.48-0.54 — on samples sitting just under
the cutoff (PM0496-C 0.913, PM0580-C 0.936, SPT22565 0.948, 8078137559 0.922).

Verified across both CRT cohorts **and all 7 call regions**, replaying the block caller from published
`het_sites.tsv.gz`:

| | global | Uganda |
|---|---|---|
| sensitivity 0.95 -> 0.90 | 42/53 (79%) -> 45/53 (85%) | 48/50 (96%) -> 49/50 (98%) |
| false-positive rate | 19/549 (3.46%) -> **19/549 (3.46%)** | 1/324 (0.31%) -> 2/324 (0.62%) |

The band `[0.90, 0.95)` holds 43 samples across both cohorts. Only **17** (sample x gene) pairs there
have a qualifying block at all — the rest are minor-clone polyclonals whose ~0.5-VAF sites never form a
run that clears `het_min_block_sites`/`het_min_block_len`, because a minor clone's alleles fall near or
below the `het_vaf_low = 0.20` window edge rather than at 0.5. **The block criteria, not the Fws gate,
are what exclude them.**

Of those 17, only **4 can co-locate with a coverage interval** — and all 4 are true CRT dups. The other
13 sit at loci with no coverage support (or off-gene: every one is `covers_gene=FALSE`), so `baf_het`
cannot fire and integrate keeps them at `no_call`. **Net new false-positive calls: zero.** The residual
cost is a handful of extra rows in `blocks/het/het_blocks.bed`, all flagged `covers_gene=FALSE`.

The clearest single discriminator among newly-admitted blocks is `covers_gene`: TRUE for all 4 true
dups, FALSE for all 13 spurious ones.

**Findings:**

- **Sensitivity is threshold-independent**: POS = 100% at every threshold down to 0.30. A real
  divergent-copy dup (25–34 het sites at VAF ~0.5 for these CN=2 CRT amplicons) is called regardless
  — **there is no sensitivity benefit to lowering `het_vaf_low`, only a false-positive cost.**
- **The noisy sWGA negatives — the hardest case — are clean at ≥0.15** (0% FP from 0.15–0.30); FPs
  appear only at 0.10 (5%) and 0.05 (15%).
- **`0.25` is the cleanest operating point**: 0% FP on *both* negative sets with 100% sensitivity.
  The current default **`0.20`** is also good (0% sWGA FP; the 7% LAB_NEG FP is two lower-quality
  single-@RG isolates, `1S5` and `D10-UCSF` — not the multi-@RG artifact, which the `--ignore-RG`
  fix eliminated: none of the merged-BAM isolates fired).
- **Lowering `het_vaf_low` is strictly worse**: FPs climb steeply below 0.20 with no sensitivity
  gain. If detecting low-level mixture (rather than divergent-copy dups) were the goal, one would
  lower it — but that trades directly against the ~2–3% error floor (§1).

**Recommendation.** Keep `het_vaf_low = 0.20` (default) for divergent-copy duplication calling;
consider **0.25** where maximum specificity on noisy sWGA cohorts is wanted (no sensitivity cost
observed).

---

## Methods (reproduce)

- **LOD titration:** pick two distinct clonal isolates; find fixed-difference sites
  (`bcftools mpileup --ignore-RG -B -q20 -Q25 -a FORMAT/AD | norm -m-`; keep sites where A alt-frac
  < 0.05 and B alt-frac > 0.95). Build mixes by `samtools view -s SEED.FRAC` (keep all of A; subsample
  B to `f/(1-f)·depthA/depthB`), `samtools merge`, then pile up at the fixed sites and record the
  observed alt VAF / alt depth per site.
- **Threshold sweep:** run `python -m pf_cnv.hetblock --vaf-low 0.05 --blacklist <bed>` once per
  sample over the CRT region (captures every candidate down to VAF 0.05), then for each threshold
  count het-status sites with VAF in `[vl, 1-vl]` and test for a contiguous block (≥5 sites, ≥1 kb,
  gaps ≤ `het_max_gap`). Field-sample BAMs and lab-isolate BAMs; labels
  from `final_samples_for_analysis_with_crt_meta.tsv`.

See also [[crt-amplicon-coordinates]], [[hetblock-artifact-blacklist]], and the module in
`src/pf_cnv/hetblock.py`.
