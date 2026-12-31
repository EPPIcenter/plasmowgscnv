# hetblock: heterozygous blocks

_P. falciparum_ is haploid in blood, so a monoclonal sample should have no heterozygous sites. A run of
them means the sample has **two or more copies of that region that differ in sequence**: a duplication,
seen without using read depth.

- **Identical copies give no signal.** The absence of a block is not evidence against a duplication.
- **Mixed infections look the same**, so hetblock counts only in monoclonal samples
  ([Fws](METHODS.md#hetblock-and-fws) ≥ 0.90).
- **A block must overlap a depth call** to support a duplication.

## How sites are chosen

hetblock finds its own SNPs in each region by default. Lists of trusted SNPs are usually too sparse there
to form a block. To use only the trusted SNPs, set `--het_denovo false`.

A site counts as heterozygous when all of these hold:

| check | default | parameter |
|---|---|---|
| total depth | ≥ 20 | `het_min_depth` |
| reads with the alternate allele | ≥ 5 | `het_min_alt_depth` |
| alternate allele fraction | 0.20–0.80 | `het_vaf_low` |
| mapping quality of the site | ≥ 55 | `het_min_mq` |
| alternate allele on both strands | | [strand-bias filter](strand_bias_artifact_exclusion.md) |
| not in a known problem region | | `het_artifact_blacklist_fnp` |

The problem regions are tandem repeats and multi-copy gene families, where wrongly mapped reads mimic
heterozygosity.

## How sites become a block

| check | default | parameter |
|---|---|---|
| sites in the block | ≥ 5 | `het_min_block_sites` |
| length | ≥ 1 kb | `het_min_block_len` |
| density of het sites, compared with outside the block | ≥ 2× | `het_min_fold_enrich` |
| largest gap between sites | 4 kb | `het_max_gap` |
| largest gap between two good blocks that are joined | 10 kb | `het_bridge_gap` |

Gaps are normal: copies can match for a stretch, or a problem region can sit in the middle. One sample can
have several blocks.

To set the joining gap for one region, add a `bridge_gap` column to the regions file. `max_block_gap` in
`het_summary.tsv` shows the gap that would need bridging.

## What it can detect

The limit is the share of reads that carry the less common allele:

| less common allele | typical case | detected? |
|---|---|---|
| about 50% | two copies, one of each | yes |
| about 33% | three copies, one different | yes |
| about 20% | | about half of sites |
| under 20% | contamination, minor strain | no, by design |

Depth matters too, because a site needs 5 alternate reads. That is 17% of reads at 30×, but only 5% at
100×.

**Do not lower `het_vaf_low` to find more duplications.** Real ones sit well above 20%, so it mostly adds
false sites. If a noisy sWGA cohort gives false blocks, raising it to 0.25 is reasonable.

## Reading the output

`hetblock/het_summary.tsv` has one row per sample and region:

| column | meaning |
|---|---|
| `present` | `True` if a good block reaches the gene, within 2 kb |
| `blocks`, `n_blocks` | every good block, as `start-end:sites` |
| `block_start`, `block_end` | the main block, with the most sites |
| `median_vaf` | typical alternate allele fraction in the main block |
| `monoclonal`, `fws` | whether the result can be interpreted |
| `reason` | why no block was reported |

`present` describes the gene only. `integrate` uses every good block that overlaps the depth call, even
one beside the gene.

Do not read copy number from `median_vaf`. A value of 0.5 could be two copies, or four copies split evenly.

`hetblock/het_sites.tsv.gz` lists every site, including rejected ones and the reason. The blocks are also in
`blocks/het/`, and near misses in `blocks/het_subthreshold/`.
