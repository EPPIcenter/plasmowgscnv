# wgs_cnv_workflow

A generalizable Nextflow pipeline for **copy-number variation (CNV) calling in _Plasmodium
falciparum_** at drug-resistance loci (`crt`, `gch1`, `mdr1`, plasmepsin 2/3; deletions at
`hrp2`/`hrp3`). It combines three orthogonal lines of evidence, each an independent, composable
module:

1. **Coverage** — GATK gCNV (a hidden-Markov model over read-depth bins). Finds duplications
   ≳ several kb; blind to sub-kb events by design.
2. **Breakpoints / faceaway** — everted (and same-direction/DTD) read-pair proportions at
   curated breakpoints. The only evidence that survives sWGA for small events, and the only
   thing that localizes a junction.
3. **Heterozygosity** — in a monoclonal haploid, a contiguous block of ~0.5-VAF SNPs is a
   duplication of divergent copies. Independent of coverage and of any SV caller.

**Coverage gives extent, breakpoints give edges, heterozygosity gives the divergence tract.**
They have a strict logical relationship (het ⊆ coverage-block ⊆ region between breakpoints).
Agreement across all three is the call; disagreement is diagnostic.

## Evidence truth table

| coverage step | het block | faceaway junction | interpretation |
|:---:|:---:|:---:|---|
| ✓ | ✓ | ✓ | real duplication, divergent copies — highest confidence |
| ✓ | ✗ | ✓ | real duplication, identical copies (recent / gene-converted) — het alone would miss it |
| ✗ | ✓ | ✗ | collapsed paralog / mismapping — **not** a duplication |
| ✗ | ✗ | ✓ | chimera (sWGA phi29 artifact) — e.g. the phantom 372 kb / 442 kb CRT "breakpoint" |
| ✓ | ✓ | ✗ | duplication whose junction is repeat-embedded (no split reads, degraded MAPQ) |

The `integrate` module (Phase 3) emits a final call **plus a concordance-class column**
implementing this table, so disagreements are surfaced rather than silently averaged.

> **sWGA skepticism is a feature.** These libraries are selective whole-genome-amplified
> (phi29). Delly `-t DUP` on them produced a recurrent phantom 70 kb CRT "duplication" with
> zero split reads; Delly `-t ALL` produced ~59,000 INV calls (the phi29 inverted-chimera
> signature). **Never trust an SV/coverage call without a second orthogonal line and a
> panel-of-normals recurrence filter** (`pon` module).

## The one parameter that governs coverage resolution

GATK gCNV's `--cnv-coherence-length` (`gcnv_cnv_coherence_length`, default **10000**) is the
HMM's expected CNV length scale:

- A ~22.9 kb CRT duplication is **well within reach** — coverage will find it.
- A ~435 bp GCH1 **promoter** duplication is **invisible** to coverage — it is a
  faceaway-only target. Do **not** "fix" this by dropping the coherence length to 500; that
  destabilizes the HMM. The limitation is documented, not worked around.
- `--max-copy-number` (`gcnv_max_copy_number`, default 5) is fine for CRT but saturates for
  SE-Asian GCH1 arrays (CN up to ~11); raise it via config if needed.

## Inputs (genome-agnostic)

- `--bam_dir` — directory of indexed BAMs (required). Sample id = filename up to the first
  `.` by default (`8078137835.sorted.dup.pf.bam` → `8078137835`); configurable via
  `--sample_id_delim`.
- `--genome_fnp` — reference FASTA (required for coverage/het stages). **Must contain a
  superset of the contigs in the BAM headers**, or GATK fails its sequence-dictionary
  compatibility check. The project BAMs were aligned to a combined Pf3D7+human reference and
  only Pf reads retained, but the human `@SQ` lines remain in the header — so point
  `--genome_fnp` at that combined reference (`Pf3D7_human.fa`), not a Pf-only FASTA. Intervals
  and excludes are restricted to `target_contigs` (the 16 Pf contigs).
- `--het_trusted_sites_fnp` — **required for the het module**: curated biallelic-SNP trusted
  sites (VCF or BED). The het module fails loudly if unset; it never falls back to de-novo
  calling.

Everything else — contig names, gene coordinates, bin size, gCNV/faceaway/het params,
thresholds — lives in [`conf/params/pf_cnv.config`](../conf/params/pf_cnv.config) and the
`assets/` TSVs. No such value is hardcoded in code.

## Quickstart (Phase 0: faceaway)

```bash
# one-time: build the conda envs (native arm64 where possible; delly/gatk via osx-64)
mamba env create -f envs/pf_cnv.yml
mamba env create -f envs/gatk.yml
mamba env create -f envs/delly.yml

# run breakpoint (faceaway) evidence on a directory of BAMs
nextflow run main.nf -profile conda,local --bam_dir /path/to/bams --outdir results
```

Outputs: `results/faceaway/<sample>.faceaway.tsv` (per-breakpoint counts + proportion),
`results/faceaway/<sample>.mate_landing.tsv` (diagnostic: where the mates actually land — a
real junction clusters them tightly just inside the second breakpoint; a chimera scatters
them), and `results/qc/bpcheck.log`.

A faceaway "call": `proportion ≥ 0.025` with `≥ 40` reads (MalariaGEN's rule;
`faceaway_proportion_threshold` / `faceaway_min_reads`). Note `--faceaway_min_mapq` defaults
to **0** to reproduce MalariaGEN exactly; raising it to ~20 is what separated real junctions
from the MAPQ~48 phi29 chimera in this project.

## Software environments

Software is declared **per process**: each module sets its own `conda` (env YAML) and
`container` image, selected by `-profile {conda,mamba,docker,singularity,apptainer}`. The
in-repo `pf_cnv` package is provided to processes via `PYTHONPATH`, so a conda env only needs
the scientific deps, not a pip install. GATK gCNV is the one heavyweight dependency and the
`broadinstitute/gatk:4.5.0.0` container is the reproducible path for it.

## Build status / phasing

| phase | modules | status |
|---|---|---|
| 0 | `faceaway`, `bpcheck`, `exclude`, assets, envs, config/resource model | **done — faceaway runs green** |
| 1 | `hetblock` (optional trusted sites + strand-bias artifact filter) | **done — discriminates known CRT positives from negatives** |
| 2 | GATK gCNV stages 01+03, per-cohort (`coverage_gcnv`), container-based | **done — runs in the GATK container; needs full cohort for trustworthy calls** |
| B | de-novo coverage-bias clustering (`cluster`, mosdepth + Ward) for cohort assignment | **done — cleanly separates sWGA / gDNA / lab-isolate biases** |
| + | `naivecov` (mosdepth coverage-ratio), `fws` (monoclonality gate) | **done — validated on the positives** |
| 3 | `genotype` (rule-based, replaces Streamlit), `integrate` (truth table), `pon` | **done — positives integrate to a concordant amplification call** |

**Phase 3 integration.** `genotype.py` ports MalariaGEN's genotyper rule verbatim (the
>5-segments-per-contig guard is what makes the noisy sWGA negative *uncallable* rather than a
false positive). `integrate.py` combines coverage GT + het (only when Fws says monoclonal) +
faceaway + naivecov into a `concordance_class` + `final_call` per the truth table above — on the
CRT positives it yields `amplification` / `dup_repeat_embedded_junction` (coverage + het +
naivecov agree, faceaway silent because the Ugandan junction isn't a curated breakpoint), and
`no_call` for the negative. `pon.py` blacklists features recurring in ≥ X% of the cohort (the
recurrent sWGA artifacts). 27 unit tests; full pipeline parses and the Python lines are all
validated on the project BAMs.

**Fws monoclonality gate.** gCNV works on any complexity of infection, but the het-block caller
is only valid on **monoclonal** samples. `fws.py` (a pure-Python reimplementation of
`moimix::getFws`) computes Fws per sample from cohort allele depths at the trusted sites,
**excluding the CNV call windows** (a CNV there would inflate heterozygosity and falsely depress
Fws). Fws ≥ 0.95 ⇒ monoclonal; hetblock is gated on it. On the 20 immrse samples: 18/20
monoclonal (both CRT positives ≈ 0.985–0.994 despite their duplication), and it flagged one
clearly polyclonal sample (Fws 0.69) where het-block would be invalid.

**Naive coverage test.** `naivecov.py` is a transparent complement to gCNV: mosdepth over a broad
per-gene window, normalised per-sample by chromosome median then per-window by the within-cohort
median, then a sustained-block finder. Broad windows capture novel events; `in_call_region`
annotates blocks (integrate requires het/gCNV concordance to reject sWGA-noise blocks). On the
positives it lit up the CRT event at ~1.7–1.9×, concordant with het and gCNV.

> **gCNV needs the full cohort + all gene windows.** A 20-sample, all-6-windows run (4,031
> filtered bins) gave clean concordant calls — both CRT positives at dCR ≈ 1.86–1.88 with a
> genotyped CN=2 segment over ~398–442 kb (matching the het block); the earlier single-window
> smoke test was undertrained. The segment genotyper still over-calls on sWGA, which is why
> `integrate` + `pon` (require a second orthogonal line) are essential.

**gCNV needs the container.** The conda `gatk4` package omits the gCNV Python stack
(`gcnvkernel`/Theano) and it is unbuildable on osx-arm64, so the GATK gCNV steps run from
`broadinstitute/gatk:4.5.0.0` (`-profile docker`/`singularity`); see [../docker/README.md](../docker/README.md).
gCNV is trained **per cohort** from a required `--cohort_manifest_fnp` (`sample<TAB>cohort`).
Trustworthy calls need the full cohort across all gene windows — a small single-window smoke
run is undertrained and will produce spurious calls (as expected on noisy sWGA coverage).

**De-novo cohorts.** `--run_cluster` runs mosdepth over core-genome windows and clusters
samples by their relative-coverage (bias) profile, emitting a `cohort_manifest.tsv` for gCNV so
only same-bias samples train together. Defaults to a Ward correlation-distance cut (robust
across projects, where the number of biases varies).

On the project's known CRT-positive BAMs, `hetblock` (de novo, no trusted sites) called a
contiguous ~0.47-VAF block from ~401,883 across the CRT locus (median VAF ~0.5 ⇒ 2 copies,
`present=True`) in both positives and no block in a negative — while faceaway at the five
curated CRT breakpoints stayed silent (the Ugandan architecture's junctions aren't in the
SE-Asian/Laos curated set). This is exactly the coverage/het-vs-faceaway complementarity the
truth table encodes.

See [METHODS.md](METHODS.md) for the provenance of every ported number.
