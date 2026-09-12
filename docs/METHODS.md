# METHODS — provenance of hardcoded numbers and design decisions

Every scientific constant in this pipeline is traceable to a source. When a value is changed
from the MalariaGEN reference implementation, the old→new and the reason are recorded here.

## Reference implementation

Ported from **`malariagen/malariagen-pf8-cnv-calling`** (the MalariaGEN Pf8 CNV-calling
repository). GATK gCNV numerics are preserved verbatim unless noted below; the faceaway
counter is a faithful port with named-column addressing.

## Ground truth verified on disk (2026-07-12)

These correct or confirm claims in the project brief against the actual files:

- **Reference FASTA** is `Pf3D7_human.fa` (extension `.fa`, not `.fasta`), with
  `Pf3D7_human.dict` and `Pf3D7_human.fa.fai` beside it. The MalariaGEN `main.nf` trick of
  deriving the dict by string-replacing `fasta`→`dict` does **not** apply; derive by stripping
  the real FASTA extension.
- **Mitochondrion contig is `Pf_M76611`** (verified in both the reference `.dict` and the BAM
  headers), **not** `Pf3D7_MIT_v3` as the brief stated. This matches MalariaGEN's naming.
- **Pf contig set (16):** `Pf3D7_01_v3`…`Pf3D7_14_v3`, `Pf3D7_API_v3`, `Pf_M76611`. The BAMs
  are aligned to a **combined Pf3D7+human** reference (471 contigs); despite the `.pf.bam`
  filename, the human `@SQ` lines remain in the header. Intervals/excludes must be restricted
  to the Pf set. GATK requires the reference to be a **superset** of the BAM header contigs,
  so the combined reference (not a Pf-only FASTA) must be supplied.
- **Read/insert metrics** (sample SAMPLE02): mean read length 143 (max 150), insert size
  426 ± 164 bp — consistent with the faceaway `region_size=600` default.

## Gene coordinates (from `Pf3D7.gff`, 1-based `gene` features)

| gene | gene_id | locus |
|---|---|---|
| CRT | PF3D7_0709000 | Pf3D7_07_v3:403222–406317 |
| MDR1 | PF3D7_0523000 | Pf3D7_05_v3:957890–962149 |
| GCH1 | PF3D7_1224000 | Pf3D7_12_v3:974372–975541 |
| plasmepsin 2 | PF3D7_1408000 | Pf3D7_14_v3:293471–294832 |
| plasmepsin 3 | PF3D7_1408100 | Pf3D7_14_v3:297468–298823 |
| hrp2 | PF3D7_0831800 | Pf3D7_08_v3:1374236–1375299 |
| hrp3 | PF3D7_1372200 | Pf3D7_13_v3:2840727–2841703 |
| K13 (kelch13) | PF3D7_1343700 | Pf3D7_13_v3:1724816–1726997 |

`assets/call_regions.onebased.tsv` widens each gene's coverage window to the union of its curated
breakpoint coordinates + 2 kb flank. **CRT is widened to 363968–442800** (brief directive: the
divergence tract extends well distal of the gene; MalariaGEN's gene-only 402,385–406,341 is
too narrow).

**Genes without curated breakpoints.** A locus can be added to `assets/call_regions.onebased.tsv` with no
entry in `breakpoints_{tandem,dtd}.tsv`: the coverage lines (gCNV, covscan's segment line,
naivecov) and hetblock are
driven entirely off `call_regions.onebased.tsv`, and the junction lines (faceaway, amplicon scoring) simply
contribute nothing for a gene they have no breakpoints for — `integrate` records `faceaway_call=0`
and blank `amplicon_ef`, so the call rests on coverage ± het concordance (max confidence
`moderate`; `high` needs a second independent line). **K13** is carried this way: with no
suspected junctions, its call window is the gene centre ±250 kb (1,475,906–1,975,906), matching the
gCNV/naivecov analysis window (`gcnv_window_flank` / `naivecov_flank`) so no discovered block is
gated out for falling outside a narrower curated window. Two consequences: (a) that 500 kb is
excluded from the Fws SNP panel (call windows are Fws-excluded by design), and (b) chr13 now
carries a second interval-of-interest, which shifts the contig-level CN=1 occupancy statistics used
by the hrp3 genotype guards — gCNV must be re-run cohort-wide, not `-resume`d. Narrow the window
once real breakpoints are known.

## Curated breakpoints (`assets/breakpoints_{tandem,dtd}.tsv`)

Copied from MalariaGEN stage 05 (`tandem_dup_breakpoints_20250128.txt`,
`dup_trpinv_dup_breakpoints_20250128.txt`) with one fix:

- **`PfMDR1_dup_5`**: `second_breakpoint_end` `865428` → **`965428`**. `865428 < 965409`
  (the `second_breakpoint_start`) is a digit transposition. `src/pf_cnv/bpcheck.py` now
  fails CI on this class of error (start ≤ end, ascending breakpoints, unique ids).

**GCH1 promoter — MOVED OUT of the tandem catalogue (2026-09-08).** The row formerly carried
there as `PfGCH1_promoter_dup_1` (`use=0`) has been **deleted**, because a `use=0` row is one
edit away from being switched on and enabling it would not do what the person expects: at ~437 bp
the event is smaller than one covscan window (500 bp), 14× below `--fine-min-span` and 46× below
`--min-span`, so every footprint consumer averages it away, and via faceaway it fired in ~half of
all samples.

It now lives in **`assets/microdup_regions.onebased.tsv`** and is called by
`src/pf_cnv/microdup.py` + `microdup_cohort.py`, which are built for sub-kilobase events. Measured
coordinates are **Pf3D7_12_v3:973,804–974,240 (437 bp)**, confirmed TANDEM: 82.9% of reads clipped
at the left edge carry a head matching reference ending at the right edge, versus 0 of 13 in
non-carriers. The `use=1` GCH1 breakpoints still capture the SE-Asian gene amplifications; the
African promoter events are now covered by microdup rather than being a documented gap.

**Two rules exist specifically to keep the neighbouring WHOLE-GENE amplifications out of this
locus**, both measured on the global monoclonal 602 cohort (43 Pf8-confirmed GCH1 gene dups):

- **`--min-junction-frac` (0.10).** Where the junction is the only signal it is judged as a
  fraction of the reads clipped at the edges, not as a bare count. `PfGCH1_dup_8` is a 2.2 kb
  amplicon that shares the promoter unit's LEFT breakpoint to within 4 bp, so its carriers pile up
  clipped reads at exactly our edge (median 58.5 per sample vs 13.0 in gene-negatives). One reached
  a confident call on 2 matches out of 126 clipped; every real carrier sits at 0.21–0.61. The floor
  is waived when both depth steps agree, since the structure is then already corroborated.
- **The cohort z alone can never reach a dup call**, only `ambiguous`. Amplicons
  `PfGCH1_dup_1/8/9` cover the promoter *and* both step windows while their own breakpoints fall
  outside the flank windows, so the steps cancel to ~1.0 while the ratio genuinely doubles. A
  z-only rule promoted 10 such samples with zero junction reads, and Pf8 gene-dup carriers were
  promoter-called at 18.6% against 10.9% of gene-negatives; requiring a per-sample signal took that
  to 0 of 43. Both rules together change **nothing** on the Uganda 374 cohort, where the promoter
  runs at 80% prevalence.

## faceaway / same-direction (`src/pf_cnv/faceaway.py`)

- Window arithmetic, orientation predicates and the `pos < mpos` guard are MalariaGEN's
  exactly. `region_size=600`, `region_offset=100` are the reference defaults.
- **`--min-mapq` exposed** (default **0**, reproducing MalariaGEN's `mapping_quality > 0`).
  Documented that ~20 separated real junctions from the MAPQ~48 phi29 chimera here; kept
  configurable so the default matches the reference.
- **Mate-landing diagnostic** added (not in MalariaGEN): histograms where the mates of
  start-window reads actually map. This is what caught the phantom 372 kb / 442 kb CRT junction.
- Integration thresholds (MalariaGEN stage 06): `faceaway_proportion_threshold = 0.025`,
  `faceaway_min_reads = 40`, per-gene max over breakpoints.

## GATK gCNV (stages 01 + 03) — numerics preserved

- `gcnv_bin_length = 500` (PreprocessIntervals bin size).
- `gcnv_cnv_coherence_length = 10000` — HMM CNV length scale. Governs the sub-kb blindness
  (see README). **Not changed.**
- `gcnv_max_copy_number = 5`; `gcnv_autosomal_ref_copy_number = 1` (haploid);
  haploid contig-ploidy priors `PLOIDY_PRIOR_1 = 0.98`, `PLOIDY_PRIOR_0 = 0.0`.
- GC bounds `0.125–0.9` (AT-genome-tuned) — the actual bin-pruning filter, together with the
  low-count and extreme-percentile filters.
- **Mappability filter (`--minimum-mappability 0.9`) is inert** in MalariaGEN because
  `AnnotateIntervals` is run without a mappability track, so the column it filters on is
  unpopulated. If mappability filtering is wanted, a track must be generated (e.g. `dicey`/GEM)
  and fed via `--mappability-track` (`gcnv_mappability_track_fnp`). Flagged as a decision point.

## Heterozygosity block caller (`src/pf_cnv/hetblock.py`, Phase 1)

New module, no MalariaGEN equivalent. Requires a user-supplied curated biallelic-SNP trusted
sites file (`het_trusted_sites_fnp`). Depth/VAF cutoffs that worked in this project, exposed as
params: total depth ≥ 20, alt depth ≥ 5, `0.3 < VAF < 0.7`, block max internal gap 4 kb,
mpileup `-q 20 -Q 25 -d 3000`. Copy number from median VAF via (n−1)/n (median ~0.50 ⇒ 2
copies, ~0.33/0.67 ⇒ 3). Normalized against per-sample outside-block baselines, not an absolute
rate. **Provenance of the trusted-sites file is the user's responsibility** and must be recorded
here when finalized (project value: `trusted_snps.bed`, 27,897 biallelic SNP sites over
the Pf contigs).

### Anchored block bridging (`het_bridge_gap`, default 10,000)

`het_max_gap` is one knob doing two incompatible jobs. Raise it and isolated het calls scattered
across a call window chain into one meaningless block; leave it at 4 kb and a genuinely divergent
duplication shatters. Bridging joins **block to block**, never block to stray: both sides must clear
`het_bridge_min_sites` (and `het_bridge_min_len`). Small runs between two bridging anchors are
absorbed and counted, but can never *terminate* a bridge.

**The gap that motivated this is our own blacklist, not copy identity.** On 94 local BAMs, 26 of the
45 chr11 divergence carriers fracture, and every one fractures at the *same* place: the recurrent
1,990,286–1,995,325 hole is `PF3D7_1149500` (RESA2 pseudogene) from `paralog_genes.bed`, which masks
2.66 kb outright. 46 of the 94 samples have candidate het sites dropped inside it as `blacklist`
(HB3 has 6, at VAF 0.29–0.79). The divergence continues across the gap; bridging spans a blind spot
rather than inventing anything. Median gap 5,039 bp, range 4.1–8.5 kb.

**10,000 is measured, on 976 real samples × 7 loci.** Replaying every published
`hetblock/het_sites.tsv.gz` from IMMERSE Uganda (374) and the global cohort (602), **every value up
to 15 kb changes not one call at any locus** — CRT, MDR1, GCH1, plasmepsin2/3, hrp2, hrp3, K13.
Scored against amplicon truth at CRT, `present` is flat at every setting: Uganda 48 present / 48 TP /
**0 FP** (96% recall, 100% PPV), global 49 / 45 / 4 (85% / 92%). What changes is the description —
Uganda CRT 72 → 56 blocks, global 82 → 76, chr11 25 of 26 fractured carriers collapsing to one block.
Calls first move at **25 kb**, and only at plasmepsin2/3 (1 Uganda sample, 4 global), so 25 kb is the
ceiling, not the target.

> **Bridging requires Fws.** An earlier reading of this evidence — "CRT needs bridging off, it adds
> non-carriers" — was wrong. It came from a 94-BAM lab set run *without* Fws, so every row was
> `monoclonal=unknown` and the gate never fired; all 6 apparent false positives there are polyclonal
> (Fws 0.45–0.74), and the set also contains engineered titration mixtures and lab crosses. Do not
> interpret het on a mixed cohort without the monoclonality gate.

**Per-region override.** The region TSV takes an optional `bridge_gap` column that overrides
`params.het_bridge_gap` for that locus. Nothing needs it today — the global value is safe everywhere
measured — but the diversity available to divergence-calling really is locus-specific, so the escape
hatch stays. The module emits the resolved value itself, *before* `ext.args`, which is why
`conf/modules.config` must not carry a `--bridge-gap` of its own (argparse takes the last flag).

To calibrate a new locus: a normal run writes **`max_block_gap`** per (sample × region) into
`hetblock/het_summary.tsv` — the widest gap between consecutive qualifying blocks, i.e. exactly what
`bridge_gap` would have to span. Then confirm against truth that raising it adds no non-carriers.

### Add-on regions (`extra_regions_fnp`)

`assets/extra_regions.onebased.tsv` uses the `call_regions.onebased.tsv` schema plus two optional columns —
`bridge_gap` (hetblock) and `lines`, a comma-separated opt-in naming which evidence lines consume
the row (`hetblock`, `covscan`; blank = all). It is read by those lines and **nothing else**: a row
here never becomes a call-regions locus — no gCNV interval, no naivecov footprint, no Fws exclusion,
no covscan-blacklist exemption, and no `final_call` row of its own. `integrate` attaches the result
to the gene named in `HET_SIDECAR` / `COVSCAN_SIDECAR`.

covscan additionally scores each row **as a footprint over its own span**. For a catalogued locus the
call window is deliberately wider than the footprint; for an add-on locus the region *is* the event,
so they coincide. That distinction is what makes this route work at all — see below.

Add-on regions are appended to covscan's locus list *after* the fine targeted rescan is computed, so
they get the coarse pass and the footprint aggregate but **not** the fine pass. That is deliberate —
the fine pass is scoped to the catalogued loci because it is expensive, and an add-on footprint is
wide enough that its aggregate carries the signal on its own. Verified on the hrp cohort: including
chr11dup in the fine pass changes the footprint aggregate z in **0 of 1,617** rows and the sidecar's
scoring not at all (87% precision, 94% on agreement, either way). It only removes 179 spurious
`segment_call=del` rows at a duplication locus.

## hrp2/hrp3 deletion handling (`src/pf_cnv/delbreak.py`)

Deletions are called differently from amplifications and are grounded in **Hathaway, Kim et al.
eLife 2024** (doi:10.7554/eLife.93534), not the MalariaGEN manual-IGV step. A deletion requires
coverage **and** a breakpoint mechanism; coverage-only stays uncallable.

The chr11/chr13 breakpoint sits inside a **15.2 kb paralogous rRNA segmental duplication**
(chr11 1,918,030–1,933,379; chr13 2,792,023–2,807,386) where reads multimap — so the junction is
never hunted there. Instead patterns are read off **unique-sequence coverage** (0-based, 3D7 v3):

- **pfhrp3 13-11++** (most common): chr13 unique 3′ window `2,841,776–2,844,785` ≈ 0 (deleted)
  **and** chr11 unique post-paralogy window `1,933,379–2,003,328` ≈ 2× (duplicated).
- **pfhrp3 13-5++**: chr5 `952,668–979,203` (incl. pfmdr1) ≈ 2× + discordant chr13(~2,835,587)→chr5
  read pairs (that breakpoint is 3′ of the paralogy, unique).
- **pfhrp3 13-TARE1 / all pfhrp2**: telomere healing — TARE1 at the coverage drop. pfhrp2
  (chr8 `1,375,557–1,387,982`) occurs only by telomere healing.

**TARE1** = the degenerate 7 bp repeat **`TT[CT]AGGG`** (Vernick & McCutchan 1988); detected by
counting ≥2 unit occurrences per read (imperfect tandems), either strand. Validated on lab
strains: HB3 / PfSD01 → 13-11++; Dd2 / D10 → pfhrp2 telomere healing.

**Mechanism-driven, not coverage-gated.** A depleted hrp gene window (~0) is *necessary but not
sufficient* — the same zero arises from a real deletion, sWGA subtelomere dropout, OR a
**core-genome-filtered BAM** (the region is stripped for every sample). So the call is driven by a
positive mechanism signal (chr11-dup / chr5-junction / TARE1); a depleted window with no mechanism
is uncallable, not a deletion.

### The 13−5++ junction is also MDR1 evidence (`DELBREAK_SIDECAR`)

The chr5 block that 13−5++ duplicates, `952,668–979,203`, **contains pfmdr1** (`957,890–962,149`).
So the same delbreak junction that explains an hrp3 deletion also places the breakpoint for a
**non-tandem MDR1 duplication** — an extra copy carried on chr13, with no tandem array at MDR1 and
therefore nothing for `faceaway`'s everted pairs to see. `pf_cnv.integrate`'s `DELBREAK_SIDECAR`
maps `MDR1 → (hrp3, "Chromosome 5 recombination")` and emits the evidence line
`delbreak_chr5_transposition`, giving that junction a voice on the MDR1 row where it previously
appeared only on hrp3's.

It **lifts rather than decides**: coverage must already see the extra copy at MDR1 (`cov == 1`,
class `coverage_only`), so a junction alone cannot manufacture a duplication out of another locus's
evidence. The lifted class is `transposition_dup` at `moderate` confidence — not `high`, which the
truth table reserves for two concordant *primary* lines. Measured on the 2,204-sample cohort:
**17 MDR1 rows lift** from `amplification_tentative`/low, **13 of which are externally scoreable and
all 13 are MalariaGEN Pf8 MDR1-positive (0 false positives)**, moving MDR1 confident recall against
Pf8 from **45% → 56%**.

**A tandem array and a transposition are independent and can co-occur** — 4 samples of 2,204 carry
both — so `amplification_type` lists both rather than letting one overwrite the other, e.g.
`PfMDR1_dup_28 + transposition from hrp3 (Chromosome 5 recombination)`.

**Independently corroborated by Delly.** A cohort-wide `--delly_svtype BND` run resolves this exact
junction to a single base (`Pf3D7_05_v3:979,210 ↔ Pf3D7_13_v3:2,835,593`, 0-based; MAPQ 60, PE 7–79)
and **14 of its 15 carriers are delbreak carriers (93%)** — the two callers agree on a mechanism they
detect by completely different means. Delly is **not required**: delbreak finds *more* carriers
(27 vs 15) at no extra cost, because it interrogates a known window instead of assembling a junction
de novo. This works for chr5↔chr13 precisely because **both breakends are in unique sequence**; the
same Delly run is useless at the rRNA-mediated junctions (see `docs/README.md`, *What Delly is worth
in practice*), which is why they stay delbreak's job.

### chr11 as sidecar evidence for hrp3 (`chr11dup`) — two independent lines

The 13-11++ mechanism does two things: it deletes hrp3 on chr13 and it **duplicates** the chr11
segment telomeric to the paralogy. delbreak reads that duplication off coverage — and coverage is
exactly what sWGA destroys (matched lab-strain pairs: chr11 ratio 1.737 → 0.82, under the 1.5 cut,
which is what leaves those samples `indeterminate`). Divergence between the two chr11 copies is
**coverage-independent** and survives.

The copies are divergent whenever a cross has put the chimera from one parent opposite a different
chr11 from another. Measured on the eLife 2024 Pattern-1 set (110 carriers × 382 post-homologous
chr11 microhap targets), the split is **bimodal, with an empty middle**:

| divergent targets | carriers |
|---|---|
| 0 | 72 |
| 1–2 | 12 |
| 3–5 | 5 |
| **6–10** | **0** |
| 11–25 | 6 |
| 26+ | 15 (max 61/382) |

**21/110 (19%)** clear the paper's own `conservedID > 0.98` cut. So it is **confirmatory only**:
presence supports the call, absence means nothing, since 81% of genuine carriers are near-perfect
duplicates. HB3 sits at 40/382 — an existing delbreak validation strain doubling as a positive
control.

Wiring: `assets/extra_regions.onebased.tsv` adds the window `Pf3D7_11_v3:1,933,379–2,003,328` (mirroring
delbreak's `--chr11-dup-window`; all Core, core ends 2,003,328) as a **hetblock-only** region.
`integrate.HET_SIDECAR` maps `hrp3 → chr11dup` and attaches the result to the **hrp3** row as
`call_source` token `hetblock_chr11_divergence` — the sidecar never gets a row of its own. It
**lifts a `deletion_tentative` from low to moderate confidence and never decides**: divergence proves
chr11 is duplicated, not that the extra copy is on chr13 (that comes from hrp3 being depleted in the
same sample), and at 19% sensitivity with unmeasured specificity in non-carriers, promoting on
presence alone would outrun the evidence. Polyclonal samples abstain (`NA`), as everywhere else het
is used.

#### covscan over the same span: pooled z

The second, complementary read. hetblock sees only the 19% of carriers whose copies diverged;
covscan's aggregate z over the 70 kb speaks for the rest, because it is a coverage measure. On the
hrp cohort (1,617; 281 windows pooled) it separates cleanly:

| | n | z median (p25–p75) | median `cn_est` |
|---|---|---|---|
| Pattern-1 (13-11++) | 104 | **8.8** (5.8–12.5) | **1.90** |
| everyone else | 1513 | −0.1 (−1.1–1.0) | 1.00 |

**It is a confirmation line and must never be wired as a calling one.** Against delbreak's incumbent
chr11 test on the same cohort:

| line | n | TP | precision | recall of 110 |
|---|---|---|---|---|
| delbreak chr11 mechanism | 150 | 88 | 59% | 80% |
| covscan chr11 footprint (QC-gated) | 55 | 48 | **87%** | 44% |
| union | 154 | 88 | 57% | 80% |
| **both agree** | 51 | 48 | **94%** | 44% |
| covscan only | 4 | **0** | 0% | — |

covscan adds **zero** unique true positives and rescues **none** of delbreak's 73 indeterminates, so
the union is worse than delbreak alone. What it buys is that agreement takes delbreak from 59% to
**94%** precision. Its 44% recall is mostly covscan's own QC gate abstaining on 47 of the 110, which
is the known non-recoverable loss, not a miss. Like the het sidecar it lifts `deletion_tentative`
from low to moderate and never decides.

Reach is where the two differ most: covscan is admissible on 1,236/1,617 samples, while het
divergence exists in only 19% of carriers at all.

#### Why a footprint rather than discovery

covscan's unsupervised discovery **cannot** find this event, and that is not a bug. Discovery is a
*recurrence* statistic: it counts segments stacking on a 1 kb bin and requires
`round(--discover-min-frac × n_samples)`. The chr11 dup is carried by **more** samples than the
chr13 deletion that clears the floor (96 vs 81) and still fails it (peak 74 vs 84), because its
per-sample segments are half as long (median 16.7 kb vs 33.3 kb) with scattered bounds, so nothing
coincides — a flat plateau of 42–69 carriers per bin against the deletion's distal ramp to 75. The
scatter is measurement noise, not breakpoint variation: the true proximal edge is inside the masked
rRNA paralogy and the distal edge is the core boundary, so neither is visible to the scan.

Measured and rejected: counting distinct carriers per bin (still 71 < 81, and it would *remove* the
chr13 del candidates, 84 → 75); a rolling union over 20 kb (admits it at 82, but inflates passing
bins 50 → 120 for dup and 143 → 255 for del). An aggregate over a fixed span sidesteps the whole
question, which is what `--footprints` is for.

One reporting nuance: the sidecar row's "gene body" bounds *are* the whole window (there is no gene
here — the segment is the event), so in `blocks/het/` a `chr11dup` block reads `near_gene=TRUE` /
`overlaps_gene=TRUE` but `covers_gene=FALSE` unless it spans all 70 kb. `covers_gene` is not the
field to filter on for this locus.

**Data requirement.** delbreak needs **full-genome (not core-filtered) BAMs**. The core boundary on chr13 is 2,791,900 — a BAM filtered to core has no reads over the paralogy or hrp3, so
hrp3 deletion cannot be assessed. The tool emits `subtelomere_covered=False` in that case so the
result is flagged as uncallable-by-provenance rather than silently mis-called. sWGA additionally
degrades the surviving chr11-duplication signal, so even full-genome sWGA hrp3 calls are noisy.

## gCNV segment quality: QS vs QA (`src/pf_cnv/genotype.py`)

**QS is largely a length measure, not a quality score.** GATK defines it as the phred probability
that *at least one* bin in the segment agrees with the call; "at least one" is easier to satisfy the
longer the segment, and log10(QS) tracks log10(bin count) at r=0.61. `QA` (all bins agree) is the
strict counterpart, and `QSS`/`QSE` score whether the segment's start/end are genuine changepoints
(unused here).

**Provenance of the 400.** It came from MalariaGEN's Pf8 genotyper, ported verbatim, *not* from
GATK — GATK's own filter defaults are direction-specific and mostly lower: duplications 50, het
deletions 100, hom deletions 400, applied as a `LOW_QS_SCORE` filter rather than a hard drop.

**Why 400 stayed anyway (measured 2026-08-31, CRT truth, two cohorts):**

| QS bar | global n=602 (clean) | Uganda n=374 (sWGA, QC-filtered) |
|---|---|---|
| 400 | 66% recall / 97% PPV | 57% / 67% |
| 200 | 75% / 93% | 71% / 54% |
| 100 | 83% / 90% | 89% / 46% |
| 50 | 85% / 87% | 96% / 42% |

Dropping to 200 gains 5 TP for 2 FP on clean data but 4 TP for 9 FP on sWGA. Uganda never exceeds
67% PPV at any bar because gCNV is compromised there (median dCR 1.13–1.33 against 1.002 clean), so
tuning to it would be tuning to a broken method.

**`or QA >= 40` was removed** from the amplification rule: on the 602-sample cohort it admitted zero
extra true duplications and one extra false positive. QA is now informational, as GATK treats it.
QA is not a weak *ranker* (AUC 0.920 vs QS 0.929) — its scale is compressed, so no usable cutoff
exists (`QA >= 40` alone recovers 30% of true calls).

**Split by direction** into `genotype_qs_dup` / `genotype_qs_del` (both 400), because a single bar
is what neither source does. **Only CRT has been swept**: CRT dups are attenuated (~1.2–1.8 copies)
where MDR1/plasmepsin sit at 2.2–2.7, and the deletion bar is untested against hrp2/hrp3 truth.

## covscan (`src/pf_cnv/covscan.py`)

Second read-depth line, model-free, sharing no machinery with gCNV — no HMM, no training set, no
panel of normals. Full documentation in [COVSCAN.md](COVSCAN.md); the numbers whose provenance
belongs here:

**Thresholds.** `z_call` 4.0. Reference samples selected at dispersion <= 0.35 (`ref_max_disp`),
kept below the `qc_max_disp` 0.45 tier so "clean enough to define the null" stays stricter than
"clean enough to call". Zero-coverage windows floored at 0.05 of the cohort median — without that
floor `normalise()` read a complete deletion as *average* coverage, which cost hrp3 most of its
98% recall.

**Why the null is gated on a continuous weight, not a tier.** `null_weight = n_reference / 100`.
The `full` tier is unreachable for an entire library-prep class: an sWGA group always falls back to
`ref_min_n` (50), below `null_full_n` (100), so it is permanently `provisional` however large it
grows. On the 602-sample global cohort that put 219 samples holding 24 of 53 CRT positives out of
scope while their groups actually held 83 and 90 references. Weight >= 0.8 took that cohort from
42% sensitivity / PPV 52 to 81% / 70, and is a no-op on the control and hrp cohorts, whose groups
jump straight from ~50–69 references to 300+.

**QC gate loss is not recoverable** (measured, 2026-08-31): within the excluded tier AUC is
0.56–0.78 against 0.98–1.00 admitted, PPV 11–18% against 70–86%, and a z sweep never reaches
trustworthy precision. Excluded positives are attenuated (median copy ratio 1.52 vs 2.59), not just
noisier. They are carried in `covscan_track.tsv.gz` with their `covscan_qc` for review instead.

**Small-cohort rescue** (default on). Small groups fail two ways and only one is low power: since
references are selected on dispersion rather than CNV status, a 29-sample group with 21 carriers
builds 70% of its reference set from carriers. Borrowing a similar well-powered group's references
took that group from 1/21 to 11/21 true carriers at zero false positives; cohort-wide MDR1 went
TP 178 -> 188 with FP 154 -> 147. One-directional (donor verified bit-identical, 0 call flips);
similarity measured pre-GC on the clustering's own centroid; floor 0.7 mandatory — a donor at
r < 0 inflated the recipient's *negatives* to z 9.9 while its AUC looked better, and even r=0.65
gained only false positives. No acceptable donor => `null_source = own:no_donor`, uncallable rather
than negative: forcing one across three cohorts bought +1 true positive for +34 false ones.

**hrp2 is not usable** — deletion-line PPV ~5% at hrp2 against ~81% at hrp3 (subtelomere-adjacent
noise). integrate is built so hrp2's error rate cannot manufacture a deletion call.

**External corroboration (Pf8, MalariaGEN).** On shared samples covscan makes **zero** calls Pf8
denies at MDR1 (n=1,167) and plasmepsin2. Its misses are low-copy-fraction by construction (median
`cn_est` 1.25 at GCH1, 1.15 at MDR1, against 2.21/2.45 for agreements). Caveat when citing this:
Pf8's coverage line is itself GATK-gCNV, so it is a third opinion on covscan but **not** independent
of our gCNV line; only its face-away and breakpoint lines are fully orthogonal.

## Citations to add as modules land

MalariaGEN Pf8 supplementary; Turkiewicz 2020 (PLoS Genet, GCH1 amplicon catalog);
Ravenhall 2016 (Malar J) / 2019 (Sci Rep) (GCH1 promoter and CRT duplications); Nair et al.
(MDR1 amplicon architectures, referenced in the breakpoint notes).
