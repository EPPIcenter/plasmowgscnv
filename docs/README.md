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
| ✗ | ✗ | ✓ | `faceaway_only`: tentative, low confidence (matches Pf8, which accepts face-away alone). Can be a minority-clone duplication or an sWGA phi29 chimera, e.g. the phantom 372 kb / 442 kb CRT "breakpoint" |
| ✓ | ✓ | ✗ | duplication whose junction is repeat-embedded (no split reads, degraded MAPQ) |

The `integrate` module (Phase 3) emits a final call **plus a concordance-class column**
implementing this table, so disagreements are surfaced rather than silently averaged.

> **"coverage step" is now several independent lines**, not one. gCNV (model-based), covscan
> (model-free), and naivecov each contribute separately, and `integrate` itemizes which one fired
> in `call_source` (`covscan_footprint_elevation`, `covscan_segment`, `covscan_rescued_null`, …)
> rather than collapsing them into a single tick. Each is gated by its *own* QC tier before the
> union — which measured better than lowering any one line's threshold to compensate.

> **sWGA skepticism is a feature.** These libraries are selective whole-genome-amplified
> (phi29). Delly `-t DUP` on them produced a recurrent phantom 70 kb CRT "duplication" with
> zero split reads; Delly `-t ALL` produced ~59,000 INV calls (the phi29 inverted-chimera
> signature). **Never trust an SV/coverage call without a second orthogonal line and a
> panel-of-normals recurrence filter** (`pon` module).

## Delly (optional structural-variant line)

`--run_delly true` enables an **optional, standalone** Delly line (off by default). It is the
only caller here that resolves **base-resolution breakpoint junctions** (split-read +
discordant-pair) and can see **copy-neutral rearrangements — inversions and, especially,
translocations (BND)** — which the read-depth (gCNV, covscan, naivecov) and allele-frequency (het)
lines are structurally blind to. It runs over **Core only** (the non-Core regions are handed
to `delly -x`, via `pf_cnv.exclude`), and it is **never fed into the `integrate` truth-table** —
it publishes its own `delly/` report the user reads (or ignores) separately.

**It is deliberately not gated on sWGA.** Translocations are the reason: a BND is
inter-chromosomal, so it cannot be produced by a single local phi29 chimera the way an
intra-chromosomal DUP/INV can, and it survives amplification better. So Delly runs on whatever
you give it, and instead of a gate every per-sample summary carries an **sWGA-artifact QC flag**
— on a flagged (or known-sWGA) sample the user simply ignores the Delly output, exactly as they
would for any known-sWGA library.

The flag keys on the **INV flood** (the phi29 / low-quality inverted-chimera signature; `-t ALL`
produced ~59k INV on these libraries), **not total events** — a genuinely divergent lab isolate
(7G8, Dd2, HB3 …) legitimately carries hundreds of real DELs and real CNVs (e.g. Dd2's *mdr1*
amplification, whose copy number varies between stocks), so a raw-total tripwire would mis-flag
real biology. The **primary test is the INV *fraction* of PASS calls**, which is
depth-independent — on the mixed test set non-sWGA isolates (including a deeply-sequenced
`Pf3D7`, the same-strain-as-reference noise floor) sat at **1.7–6.6 % INV**, while a floody /
low-quality library ran **~43 %**; the default `delly_flag_inv_frac = 0.20` sits cleanly in the
gap. Raw counts (`delly_flag_max_inv`, `delly_flag_max_pass`) are backstops for absolute floods.
(The flag catches sWGA *and* low-quality libraries — one non-sWGA isolate tripped it — so read it
as "Delly is unreliable on this sample," not strictly "this is sWGA".)

Outputs under `${outdir}/delly/`:

| file | contents |
|---|---|
| `delly_summary.tsv` | one row per sample: PASS + "trusted" (PASS + split-read + paired-end) counts by SVTYPE, `inv_frac`, and the `swga_artifact_flag` + reason |
| `per_sample/<s>.delly_translocations.tsv` | trusted **BND** only — both breakends, with PE/SR/MAPQ (the headline product on sWGA data) |
| `per_sample/<s>.delly_svs.tsv` | trusted intra-chromosomal **DEL/DUP/INV/INS** with spans — the general product for **non-sWGA** data |
| `blocks/delly/<s>.delly.bed` | trusted **DEL/DUP** as BED6 — joins the `blocks/` tree next to the naivecov/het/gCNV/covscan block BEDs, all sharing one name schema (`sample\|locus\|type\|overlaps_gene=\|len=\|…`; see `assets/results_README.md`) |
| `per_sample/<s>.delly_events.tsv` | every record, annotated with `trusted` — the audit trail |
| `delly_status.tsv` | one row per sample, always — `ok`, `no_call_timeout`, or `no_call_insufficient_data`. A sample that exceeded `--delly_timeout`, or whose library Delly could not fit an insert-size distribution to (too few properly-paired reads), produces no BCF and no summary row, so **this is where it is reported**: a no-call you can read, not a sample that silently vanished. Both are per-sample data properties, so they are reported and the run continues |
| `delly_recurrent.tsv` | breakends recurring across ≥ `delly_recurrence_frac` of samples — shared chimera/mapping artifacts (pon-style; note even a clean `Pf3D7` yields many core-repeat BND, so this filter matters) |
| `vcf/<s>.delly.vcf.gz` | raw Delly VCF |

> **Delly is bounded in wall-clock, and exceeding the bound is a reported no-call.** Its
> split-read/discordant-pair clustering scales with the number of anomalous pairs, and sWGA/phi29
> libraries carry millions: measured samples ran **3+ hours without finishing** while even "normal"
> sWGA took 27–45 min. `--delly_timeout` (default `3h`) caps each `DELLY_CALL`; a sample that
> exceeds it is recorded as `no_call_timeout` in `delly_status.tsv` and the run continues rather
> than jamming. Raise the timeout to give a slow sample more time — but note sWGA Delly output is
> flagged unreliable regardless.

A "trusted" event requires **PASS + split-read support (SR ≥ `delly_min_sr`) + paired-end
support (PE ≥ `delly_min_pe`)** — the split read (a precisely assembled junction) is the key
discriminator, because the sWGA phantom DUP/INV floods carried `SR=0`. This collapses a clean
isolate's ~650 PASS events to ~15 trusted, per the same skepticism the truth table encodes.

### What Delly is worth in practice (measured, 2,204 samples)

Delly was run cohort-wide with `--delly_svtype BND` to test whether it could see the **non-tandem
MDR1 duplication** — the 13−/5++ hrp3 mechanism copies chr05 ~952,668–979,203 onto chr13, and that
block *contains* MDR1, so the extra copy has **no tandem junction** and everted-pair evidence
(`faceaway`) is structurally blind to it. The result decides where Delly belongs:

| junction | sequence at the junction | delbreak carriers | Delly finds | overlap |
|---|---|---|---|---|
| **chr05→chr13 (MDR1 transposition)** | **unique both sides** | 27 | 15 | **14 (93%)** |
| chr11↔chr13 (S-type rRNA, hrp3 13−/11++) | paralogous | 174 | 43 | 14 (8% of carriers) |
| chr05↔chr07 (A-type rRNA, 05−/07++) | paralogous | 107 | 46 | **0** |

**Delly independently confirms the MDR1 transposition and is not needed to call it.** The junction
resolves to a single base (`Pf3D7_05_v3:979,210 ↔ Pf3D7_13_v3:2,835,593`, 0-based) at MAPQ 60 with
PE 7–79, and 9 of the 10 externally-scoreable carriers are MalariaGEN Pf8 MDR1-positive. But
`delbreak` already places the same junction from the hrp3 side, in every run, at no extra cost — and
finds **more** carriers (27 vs 15), because it interrogates a known window rather than assembling a
junction de novo. That evidence reaches the MDR1 call through the `DELBREAK_SIDECAR` in
`pf_cnv.integrate` (evidence line `delbreak_chr5_transposition`), which lifted MDR1 recall against
Pf8 from **45% to 56% with no false positives**. So Delly is corroboration for this mechanism, not
the detector: **leave `--run_delly` off for routine MDR1 calling.**

**Delly cannot see either rRNA-mediated rearrangement, and produces false junctions at both.** Where
the junction sits inside a paralogous repeat, Delly cannot assign read pairs to the right copy: it
misses the real event (0 of 107 known 05−/07++ carriers) and manufactures a recurrent artifact in
samples that carry nothing. Note the artifact appears in the *cleanest* libraries — all 46 false
chr05/chr07 carriers are `uniform` coverage class — because deep, well-behaved libraries are exactly
the ones with enough mismapped reads to clear the trusted-event bar. `delbreak` / `delbreak_rrna`
remain the only detectors for those loci.

> **Rule of thumb:** a Delly BND is only trustworthy where **both** breakends sit in unique
> sequence, and "unique" is the operative word — neither recurrence, MAPQ, nor repeat overlap
> settles it on its own. A two-way paralogy yields high MAPQ and exactly one partner per breakend,
> which is also what a real junction looks like. Check a candidate against an independent truth set
> (the chr05/chr07 verdict above rests on 0/107 overlap with known carriers, not on where the
> breakends sit) or on the number of *distinct partners* a breakend takes across the cohort — the
> artifact hubs here reached 205.
>
> **Do not use repeat overlap as a filter.** A/AT/ATA microsatellite tracts are the recombination
> substrate *Plasmodium actually uses* for transpositions and tandem duplications, so a real
> junction is **expected** to sit in one — and a real junction inside a long low-complexity tract
> also maps poorly, so low MAPQ is confounded in the same direction. With short reads the two
> explanations are not separable in principle; a specific locus needs long reads or an assembly to
> resolve. `delly_recurrent.tsv` is therefore a review list, not a blacklist, and it filters
> nothing.

### Mixed-reference cohorts (the mitochondrion rename)

Delly (like GATK gCNV and the het caller) requires every BAM `@SQ` contig to be present in
`--genome_fnp` and aborts otherwise. Over years of processing the reference mitochondrion was
renamed between eras — `Pf_M76611` ⇄ `Pf3D7_MIT_v3` — though it is the *same* 5967 bp sequence
(GenBank M76611) and the 14 nuclear chromosomes + apicoplast are byte-identical between the two
references. So a cohort spanning both eras cannot naively share one reference.

**For Delly this is handled automatically** (`delly_auto_dual_mito = true`, default): a one-off
`DELLY_REF` step builds a Delly-local reference that carries every name in `delly_mito_aliases`
(appending whichever is missing, sourced from the present mito), so a cohort spanning both eras
runs in one pass against a single `--genome_fnp` — no user action. It is used for the Delly step
only; the duplicate mito is excluded from calling, so calls are **byte-identical** to a native-ref
run (verified). Set `delly_auto_dual_mito = false` to run Delly against `--genome_fnp` directly (a
contig mismatch then fails loudly with a hint rather than being masked as an empty result).

For the **rest of the pipeline** (gCNV/het hit the same check), build one superset reference and
point `--genome_fnp` at it:

```
bin/build_dual_mito_ref.sh <base_ref.fasta> <out_ref.fasta>   # + .fai and GATK .dict
```

(Alternative: `samtools reheader` each BAM to a canonical mito name — normalises the archive
uniformly but rewrites every BAM. The superset reference is cheaper and needs no per-BAM I/O.)

## A malformed input BAM is reported, not fatal

`COLLECT_READ_COUNTS` writes a row to **`gcnv/gcnv_status.tsv` for every sample, always** — `ok`, or
`unparseable_bam` when GATK/htsjdk could not decode the file. A sample in the second state produces
no read counts and is therefore **absent from the gCNV line**, while the run continues.

In `--gcnv_build_library` mode each sample is counted **twice** (once over the preprocessed
intervals for training, once over the filtered ones for case calling), so it gets **one row per
pass**. They are kept separate on purpose: a failure in the training pass only drops the sample from
model training, while a failure in the case pass means it gets no calls at all — collapsing them to
one row would hide the difference. The passes read different interval sets, so a malformed read can
be traversed in one and not the other.

This exists because such a failure is a property of the *file*, not of the run: one malformed BAM in
2,500 (a read whose RG tag block had no null terminator → `BufferUnderflowException` in
`BinaryTagCodec`) failed identically on four retries and took down a whole cohort. Retrying cannot
help, so the sample is skipped and named.

The guard is deliberately narrow — it requires **both** an htsjdk parse signature in stderr **and** a
non-OOM exit code, so an out-of-memory kill (137/247/143) or any other error still propagates and
keeps its retry ladder. Being killed mid-parse must not be mistaken for a malformed file.

> **Check `grep -v ok gcnv/gcnv_status.tsv` after a run.** An empty result is a positive statement
> that nothing was skipped. Anything listed is an input file that should be investigated,
> re-aligned or replaced — not a quiet gap in the results.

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
  `.` by default (`SAMPLE02.sorted.dup.pf.bam` → `SAMPLE02`); configurable via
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

> **All the ways to run the pipeline** — the five gCNV modes (cohort / train / case / build-library /
> apply-library), evidence-line toggles, profiles, and common recipes — are documented in
> [RUN_MODES.md](RUN_MODES.md). Server runbook: [RUNNING_ON_SERVER.md](RUNNING_ON_SERVER.md).
> Hetblock's limit of detection (depth × minor-allele fraction) and VAF-threshold behaviour:
> [HETBLOCK_DETECTION.md](HETBLOCK_DETECTION.md).
>
> covscan — the model-free coverage line: how its QC tiers and null gate work, small-cohort
> rescue, and **how to work the de-novo discovery carrier table**:
> [COVSCAN.md](COVSCAN.md).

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
| + | `covscan` (model-free coverage scan — second read-depth line + de-novo discovery) | **done — confirms gCNV on the pass tier; see [COVSCAN.md](COVSCAN.md)** |
| 3 | `genotype` (rule-based, replaces Streamlit), `integrate` (truth table), `pon` | **done — positives integrate to a concordant amplification call** |

**Phase 3 integration.** `genotype.py` ports MalariaGEN's genotyper rule verbatim (the
>5-segments-per-contig guard is what makes the noisy sWGA negative *uncallable* rather than a
false positive). `integrate.py` combines coverage GT + het (only when Fws says monoclonal) +
faceaway + naivecov into a `concordance_class` + `final_call` per the truth table above — on the
CRT positives it yields `amplification` / `dup_repeat_embedded_junction` (coverage + het +
naivecov agree, faceaway silent because this junction isn't a curated breakpoint), and
`no_call` for the negative. `pon.py` blacklists features recurring in ≥ X% of the cohort (the
recurrent sWGA artifacts). 27 unit tests; full pipeline parses and the Python lines are all
validated on the project BAMs.

**Fws monoclonality gate.** gCNV works on any complexity of infection, but the het-block caller
is only valid on **monoclonal** samples. `fws.py` (a pure-Python reimplementation of
`moimix::getFws`) computes Fws per sample from cohort allele depths at the trusted sites,
**excluding the CNV call windows** (a CNV there would inflate heterozygosity and falsely depress
Fws). Fws ≥ 0.95 ⇒ monoclonal; hetblock is gated on it. On the 20-sample set: 18/20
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
curated CRT breakpoints stayed silent (this architecture's junctions aren't in the
SE-Asian/Laos curated set). This is exactly the coverage/het-vs-faceaway complementarity the
truth table encodes.

See [METHODS.md](METHODS.md) for the provenance of every ported number.
