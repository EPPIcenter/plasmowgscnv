# Excluding strand-bias sequencing artifacts from VAF-based CNV estimation

**Scope:** sWGA / NextSeq (Illumina, 2-channel) whole-genome BAMs of monoclonal _Plasmodium
falciparum_. `hetblock` scans a region for heterozygous-looking calls and uses their variant
allele fraction (VAF) to estimate copy number (CN). This document describes a class of
**sequencing artifact that produces fake het calls at fractional VAF** and must be excluded,
plus the concrete rules `hetblock` implements to detect and drop them.

## 1. TL;DR — what to exclude and why

A subset of positions produce a "variant" whose alt reads are **almost entirely on one strand**
(e.g. ~45% VAF on the reverse strand, ~0% on the forward, pooling to ~0.25–0.33 overall). These
are **not real alleles** — they are Illumina **sequence-specific errors (SSE)** driven by local
sequence context (GC islands, G-homopolymers, GGC motifs; Nakamura et al. 2011, _NAR_ 39:e90).

They are dangerous for CN-from-VAF specifically because a strand-biased artifact lands at
**exactly the fractional VAF (0.25, 0.33) that a real 4-copy or 3-copy locus would show**, so it
mimics the CNV signal it is meant to measure.

**Core rule:** a real het/CNV allele is **strand-balanced** (similar VAF on forward and reverse
reads). An artifact is **strand-restricted**. Compute per-strand VAF and drop the strand-restricted
ones.

## 2. Detection signature (per candidate site, per sample)

From strand-resolved allele depths (`bcftools mpileup -a FORMAT/ADF,FORMAT/ADR,FORMAT/SP`; after
`norm -m-`, `ADF`/`ADR` are `ref,alt` per strand):

- `vaf_fwd = alt_fwd / (ref_fwd + alt_fwd)`, `vaf_rev = alt_rev / (ref_rev + alt_rev)`
- Fisher-exact strand bias on `[[ref_fwd,alt_fwd],[ref_rev,alt_rev]]` as Phred `SB = -10log10 p`
- (optional) alt-read median base quality — SSE reads are garbage-called, median BQ often < 15

| quantity | real het / CNV allele | strand-bias artifact |
|---|---|---|
| `vaf_fwd` vs `vaf_rev` | similar | very different (one ~0) |
| Fisher SB (Phred) | low (< ~20) | very high (often > 60) |
| SOR (StrandOddsRatio) | low (< ~3) | high (> 3; artifact archetype scores 11.7) |
| alt-read median BQ | normal (≥ 25) | low (often < 15) |

## 3. Exclusion rules (as implemented in `hetblock.strand_bias_verdict`)

Let `strand_minor = min(vaf_fwd, vaf_rev)`, `strand_major = max(vaf_fwd, vaf_rev)`. Drop the site if:

1. **Strand-restricted alt:** `strand_minor / strand_major < 0.15` **and** the minor strand had
   adequate depth to have detected the alt (`min_minor_depth >= 20`) — the depth guard avoids
   flagging genuinely low-coverage strands; **or**
2. **Extreme strand bias, as an effect size:** `SOR > 3` (GATK's StrandOddsRatio on the same
   2x2 table with a +1 pseudocount, `hetblock.strand_odds_ratio`, GATK's own cutoff).

   This arm used to be `SB_phred > 60`. A Fisher Phred is a **p-value**, so it answers "am I sure
   there is a skew" — and significance grows with depth while the skew itself stays put. That made
   the old rule a different filter at every depth. Measured: a *fixed* mild skew (per-strand VAF
   0.40/0.25, ratio 0.625, i.e. a site rule 1 keeps) scores Phred 4.4 at 50x, 34 at 500x, 63 at
   1000x and 290 at 5000x — it crosses the 60 cut on depth alone. On real BAMs the Phred-only arm
   accounted for **0%** of strand-bias drops at median site depth 22–62 and **60%** at median
   depth 128. In sWGA, per-site depth spans 20 to thousands *within a single sample*, so the same
   site quality got different verdicts by local hyperamplification. SOR is scale-invariant: the
   §4 archetype scores 11.66, a balanced het 0.65, and 0.65 again at 10x the depth.

   `het_sb_phred_hard` still exists and re-enables the old arm if set; it defaults to off.

`het_mpileup_Q = 25` is the first line of defence (it removes the low-BQ garbage bases before
they are ever counted); the strand-bias filter catches artifacts whose alt BQ clears that bar.
CN is estimated from the **aggregate** of surviving strand-balanced het sites, never a singleton.

An optional per-project **BED blacklist** (`het_artifact_blacklist_fnp`) hard-excludes confirmed
positions; SSE is position-reproducible but the specific set is project/panel-specific, so it is
supplied per project, not seeded.

## 4. Worked archetype (to calibrate against)

**`Pf3D7_12_v3:975431` (ref `G`), a sWGA/NextSeq monoclonal *P. falciparum* library.** Apparent `G>A` het at pooled
VAF ~0.25–0.30 — an artifact. Representative sample: fwd alt 2/1465 (0.1%), rev alt 1021/2251
(45.4%), pooled ~27.5% (would falsely read as ~3–4 copies); alt-read median BQ 9. Reference
context: a GC island (`GGGG` at 975426–429, `GAGCACG` at 975437–443) in an ~19%-GC background;
reverse reads synthesize through the 3′ GC patch and dephase onto 975431.

- `strand_minor/strand_major ≈ 0.002` (far below 0.15), minor-strand depth ~1463 → **drop**.

## 5. Caveats

- Thresholds are tunable (`het_sb_*` params); they bias toward excluding artifacts.
- Low coverage ≠ strand bias — the `min_minor_depth` guard prevents flagging shallow strands.
- CN from VAF must be an aggregate over surviving strand-balanced sites, not any single locus.
- **Reference:** Nakamura K, et al. "Sequence-specific error profile of Illumina sequencers."
  _Nucleic Acids Research_ 2011; 39(13):e90.
