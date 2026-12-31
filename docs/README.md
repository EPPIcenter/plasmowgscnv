# How plasmowgscnv works

- [Lines of evidence](#lines-of-evidence)
- [From evidence to a call](#from-evidence-to-a-call)
- [Inputs](#inputs)
- [Known limits](#known-limits)
- [More documentation](#more-documentation)

## Lines of evidence

Each line runs independently and writes its own report. `integrate` then combines them into one call
per sample and gene.

| line | looks for | details |
|---|---|---|
| **gCNV** | read depth, using GATK's trained model | [Methods](METHODS.md#gatk-gcnv) |
| **covscan** | read depth, compared with the cohort's own quiet samples; no training | [covscan](COVSCAN.md) |
| **naivecov** | read depth, as a simple ratio to the cohort median | [Methods](METHODS.md#naivecov) |
| **faceaway** | read pairs pointing away from each other at known tandem-duplication breakpoints | [Methods](METHODS.md#faceaway) |
| **hetblock** | runs of heterozygous sites, where duplicated copies differ in sequence | [hetblock](HETBLOCK_DETECTION.md) |
| **delbreak** | `hrp2`/`hrp3` deletion breakpoints | [Methods](METHODS.md#hrp2-and-hrp3-deletions) |
| **delbreak_rrna** | loss of the chr05 end with a duplicated chr07 end | [Methods](METHODS.md#chr05chr07-rearrangement) |
| **microdup** | duplications under 1 kb, currently the `gch1` promoter | [Methods](METHODS.md#microdup) |

**Fws** decides which samples hetblock can be used for. In a mixed infection, heterozygous sites come
from different strains rather than duplicated copies, so hetblock counts only in monoclonal samples.

Two more lines publish reports and never affect a call: **evertedscan**, which searches for
uncatalogued tandem junctions, and **[Delly](DELLY.md)** (off by default), for structural variants
including translocations.

## From evidence to a call

No single line is enough. Selective whole-genome amplification (sWGA) in particular creates false
depth spikes and chimeric read pairs. A confident duplication therefore needs depth plus a second
kind of evidence:

| depth | het block | faceaway | `final_call` | confidence | meaning |
|:---:|:---:|:---:|---|---|---|
| ✓ | ✓ | ✓ | `amplification` | high | duplication with divergent copies |
| ✓ | – | ✓ | `amplification` | high | duplication with identical copies |
| ✓ | ✓ | – | `amplification` | moderate | junction not visible, often because it sits in a repeat |
| ✓ | – | – | `amplification_tentative` | low | depth only |
| – | – | ✓ | `amplification_tentative` | low | read pairs only: a minor clone or an sWGA chimera |
| – | ✓ | – | `no_call` | | usually mismapping between similar genes |

- **"Depth" here is the gCNV call.** If gCNV sees nothing but a het block overlaps a naivecov
  duplication, the result is a low-confidence `amplification` (moderate with faceaway).
- **covscan and naivecov** are listed as support. covscan can also lower confidence when it looked and
  saw nothing, or make a tentative call when gCNV has no data for the sample.
- **Deletions** need a confirmed breakpoint. Missing depth alone could be amplification dropout.
- **Poor coverage lowers confidence.** See `coverage_qc` in `calls.tsv`.

`calls.tsv` lists every line that fired in `call_source`, and `evidence.tsv` shows what each line saw.
The [results guide](../assets/results_README.md) covers every value.

## Inputs

| input | parameter | notes |
|---|---|---|
| BAM directory | `--bam_dir` | **required**; each BAM needs a `.bai` |
| reference FASTA | `--genome_fnp` | needed by most lines; `.fai` and `.dict` must sit beside it |
| trusted SNP sites | `--het_trusted_sites_fnp` | BED or VCF of biallelic SNPs, used for Fws |
| cohort manifest | `--cohort_manifest_fnp` | optional; groups samples by library prep |

- **Sample names** are the BAM filename up to the first `.`, so `SAMPLE01.sorted.bam` is `SAMPLE01`.
  Change this with `--sample_id_delim`.
- **The reference must contain every contig in the BAM headers**, or GATK stops. If you mapped to a
  combined _P. falciparum_ + human reference, use that same reference, even if human reads were
  removed later.
- **Without trusted sites, Fws does not run.** Samples are then marked `unknown` and hetblock is used
  for all of them, so mixed infections can look like duplications.
- **`hrp2`/`hrp3` and the chr05/chr07 rearrangement need full-genome BAMs.** Filtering to the core
  genome removes the regions they are read from.
- **Mixed library preps** should be grouped. See
  [cohorts](RUN_MODES.md#cohorts-grouping-samples-by-library-prep).

If BAMs in one run use different names for the mitochondrion (`Pf_M76611` and `Pf3D7_MIT_v3`), build a
reference that has both:

```bash
bin/build_dual_mito_ref.sh Pf3D7.fasta Pf3D7_dual_mito.fasta
```

## Known limits

- **gCNV misses events under a few kb.** Its expected event size is 10 kb
  (`gcnv_model_cnv_coherence_length`). Lowering this to catch small events makes the model unstable.
  Use microdup and faceaway for those.
- **gCNV copy number stops at 5** (`gcnv_model_max_copy_number`). Raise it for the large `gch1` arrays
  found in Southeast Asia.
- **gCNV training is not seeded.** Retraining can shift borderline calls. To compare runs, reuse one
  model ([CASE mode](RUN_MODES.md#case-use-a-trained-model)).
- **Small cohorts are weaker.** The depth lines learn "normal" from the cohort. covscan stays silent
  unless a prep group has about 80 good reference samples, or can borrow them from a similar group.
- **covscan is unreliable at `hrp2`**, where nearby subtelomeric coverage is noisy. It cannot make a
  deletion call by itself.
- **Identical copies have no het block.** Its absence is not evidence against a duplication.

## More documentation

[Containers](../docker/README.md) ·
[Running on a server](RUNNING_ON_SERVER.md) ·
[Run modes](RUN_MODES.md) ·
[Methods](METHODS.md) ·
[covscan](COVSCAN.md) ·
[hetblock](HETBLOCK_DETECTION.md) ·
[Strand-bias filter](strand_bias_artifact_exclusion.md) ·
[Delly](DELLY.md) ·
[Results guide](../assets/results_README.md)
