# Strand-bias filter

Illumina sequencing makes errors at certain sequences, such as GC-rich stretches and runs of G. These
errors appear almost entirely **on one strand** (Nakamura _et al._ 2011).

They matter here because, with both strands combined, the error often reaches 25–33% of reads. That is
what a real 3- or 4-copy region would show. A real allele appears on both strands, so hetblock drops sites
that do not.

## The rule

For each site, work out the alternate allele fraction on each strand separately. Drop the site if either is
true:

1. **It is almost all on one strand.** The lower fraction is under 15% of the higher one, and the weaker
   strand has at least 20 reads. The read minimum stops low depth from looking like bias.
2. **The strand odds ratio (SOR) is above 3**, GATK's usual cutoff. SOR measures the size of the bias.
   A p-value is not used, because it grows with depth even when the bias is small.

| | real site | artifact |
|---|---|---|
| allele fraction on each strand | similar | very different, one near 0 |
| SOR | under about 3 | over 3 |
| base quality of the alternate reads | normal | often under 15 |

Bases with quality under 25 are ignored before any of this, which removes many of these errors.

## Example

`Pf3D7_12_v3:975431`, G>A:

| strand | alternate reads | total | fraction |
|---|---|---|---|
| forward | 2 | 1,465 | 0.1% |
| reverse | 1,021 | 2,251 | 45.4% |
| combined | 1,023 | 3,716 | 27.5% |

The combined 27.5% looks like a real 3–4 copy site. The strands show it is not, so it is dropped.

## Settings

| parameter | default | |
|---|---|---|
| `het_sb_strand_ratio_hard` | 0.15 | rule 1: lowest allowed ratio between strands |
| `het_sb_min_minor_depth` | 20 | rule 1: reads needed on the weaker strand |
| `het_sb_sor_hard` | 3.0 | rule 2: highest allowed SOR |
| `het_mpileup_Q` | 25 | lowest base quality counted |

To exclude a position by hand, add it to a copy of
[assets/het_artifact_blacklist.bed](../assets/het_artifact_blacklist.bed) and pass that file with
`--het_artifact_blacklist_fnp`. The coordinates are 0-based BED.

## Reference

Nakamura _et al._ Sequence-specific error profile of Illumina sequencers. _Nucleic Acids Research_ 2011;
39(13):e90.
