# Ways to run `wgs_cnv_workflow`

This pipeline is two things wired together:

1. **A set of independent evidence lines** (each toggled with `--run_<x>`), and
2. **A coverage caller (GATK gCNV) that has five operating modes**, selected by parameters.

This document is the reference for every supported way to run it. For a server runbook (indexes,
containers, machine limits, staging) see [RUNNING_ON_SERVER.md](RUNNING_ON_SERVER.md); for the
scientific provenance of the constants see [METHODS.md](METHODS.md).

---

## 1. Execution profiles

Profiles combine an executor with a software-provisioning backend. Pick one of each and join with a
comma.

| profile | effect |
|---|---|
| `local` | run on this machine's cores (the only executor wired today) |
| `docker` | each process runs in its container image (`container_*` params) |
| `singularity` | same, via Singularity/Apptainer `.sif` images (typical on HPC) |
| `conda` | each process runs in its conda env (`conda_*` params / `envs/*.yml`) |

Typical: `-profile docker,local` (laptop/workstation), `-profile singularity,local` (HPC box),
`-profile conda,local` (no container runtime). GATK gCNV needs `gcnvkernel`; on Linux it *may* work
under conda but the container is the reliable path — see RUNNING_ON_SERVER.md §3.

---

## 2. Inputs

| input | flag | needed by |
|---|---|---|
| directory of indexed BAMs | `--bam_dir` | everything (required) |
| reference FASTA (+ `.fai`, `.dict` beside it; a **superset** of BAM contigs) | `--genome_fnp` | gCNV, hetblock, naivecov, delly |
| trusted biallelic-SNP BED | `--het_trusted_sites_fnp` | Fws, hetblock (curated-panel mode) |
| *(optional)* sample → population TSV | `--fws_meta_fnp` | Fws within populations (see below) |
| output directory | `--outdir` | all |

`call_regions.onebased.tsv`, the region-class BED, and the curated breakpoints ship in `assets/` and are the
defaults. Run only a subset of a messy BAM directory with `--sample_subset_fnp samples.txt` (1-column;
each line reduced to the token before the first `.`).

> **Mixed-population cohorts: group the Fws.** Fws compares within-sample heterozygosity with that of
> the *population*, so pooling distinct populations reads too high and can pass mixed samples as
> monoclonal. Give `--fws_meta_fnp meta.tsv` to score each sample within its own group. The columns
> default to `sample` and `population`; use `--fws_sample_col` / `--fws_group_col` for others (e.g.
> `--fws_group_col region`). Sample ids are BAM names up to `--sample_id_delim`.
> - **You choose the groups.** Merge small populations into neighbours yourself: small groups bias Fws
>   low, and groups under `--fws_min_group_size` (20) are flagged in `WARNINGS` but still scored.
> - **No group** (absent, blank or `NA`): scored against the whole cohort, marked `fws_basis=pooled`
>   and listed in `WARNINGS`.
> - Adding or changing the file under `-resume` does not re-run the mpileup; it re-runs the final Fws
>   step, hetblock for samples whose Fws changed, and what depends on them.

> **Core-filtered vs full-genome BAMs.** hrp2/hrp3 deletion calling (`delbreak`) needs **full-genome**
> BAMs (the chr11/13 paralogy and subtelomeres are required); core-filtered BAMs flag those calls
> uncallable-by-provenance. gCNV/amplicon/CRT work on either, but core-only training is cleaner for
> recurrent-amplicon cohorts (`--gcnv_exclude_noncore true`, the default).

---

## 3. Evidence-line toggles

Each line is independent and writes its own `outdir/<line>/` report; `integrate` fuses them into a
truth table. Defaults in `conf/params/pf_cnv.config`.

| flag | default | line |
|---|---|---|
| `--run_gcnv` | true | GATK gCNV coverage caller (see §4 for its modes) |
| `--run_faceaway` | true | everted-read-pair breakpoint evidence (no genome needed) |
| `--run_hetblock` | true | heterozygosity-divergence blocks (BAF); needs a genome |
| `--run_fws` | true | Fws monoclonality (only actually runs with trusted sites); gates hetblock interpretation |
| `--run_naivecov` | true | transparent coverage-ratio CNV test; needs a genome |
| `--run_covscan` | true | model-free coverage scan — a second read-depth line with its own 500 bp mosdepth pass, per-prep-group nulls and de-novo discovery; needs a genome. See [COVSCAN.md](COVSCAN.md) |
| `--run_delbreak` | true | hrp2/hrp3 deletion breakpoints; needs **full-genome** (not core-filtered) BAMs |
| `--run_integrate` | true | genotype + truth-table integration across whatever lines ran |
| `--run_cluster` | false | de-novo coverage-bias clustering → cohort manifest (see §5) |
| `--run_delly` | false | optional standalone structural-variant line (translocation-focused) |

Turn a line off with `--run_<x> false`. `integrate` uses whatever lines were on.

> **covscan wants a cohort manifest.** It builds its null per prep group, so without one
> (`--run_cluster true`, or `--cohort_manifest_fnp`) every sample lands in a single pooled group —
> and on a mixed-prep cohort that made prep membership the dominant signal. It also needs enough
> samples per group to build a null at all: below roughly 100 references it abstains rather than
> calling. See §5.

---

## 4. The five gCNV modes

Selected by parameters, **checked in this order** (first match wins). All converge on the same
`[cohort, model, calls, ploidy]` → POSTPROCESS path, so outputs are identical in shape.

### 4a. COHORT (default)
Train a fresh model on **this run's samples** and call them. Cohort assignment = the manifest if
given (`--cohort_manifest_fnp`), else a single `all` cohort.

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref.fasta \
  --het_trusted_sites_fnp /data/snps.bed --outdir results
```
*Use when:* you have one coherent cohort and want a self-contained call set. Assumes CNVs are rare
enough that the model isn't biased by them (gCNV's design assumption).

### 4b. TRAIN (build + publish one model, optionally on a subset)
Train **one** model — optionally on a CNV-negative subset (a panel of normals) — publish it, then
case-call everyone (unless `--gcnv_train_only`).

```bash
# train a panel-of-normals on known-negative samples, then case-call all
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref.fasta \
  --gcnv_training_subset_fnp neutral_samples.txt \
  --outdir results
# train-and-stop (reuse later via --gcnv_model_dir): add --gcnv_train_only true
```
*Use when:* CNVs are common enough that COHORT-mode training absorbs the recurrent amplicon into the
model's bias factors and erases it. Training on a CNV-rare subset keeps the frozen factors clean.
Publishes `results/gcnv_model/{gcnv-model,contig-ploidy-model}`.

### 4c. CASE — apply one supplied pre-trained model
Apply a single frozen model (from a prior TRAIN run) to all input samples. No training.

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/new_bams --genome_fnp /data/ref.fasta \
  --gcnv_model_dir        /prior/gcnv_model/gcnv-model \
  --gcnv_ploidy_model_dir /prior/gcnv_model/contig-ploidy-model \
  --outdir results
```
*Use when:* you have a validated panel-of-normals model and want to score new samples against it
(recommended for recurrent-CNV cohorts). Both `--gcnv_model_dir` and `--gcnv_ploidy_model_dir` are
required together.

### 4d. BUILD LIBRARY — de-novo cluster, per-cluster neutral PON, call in one run
Cluster the samples by coverage bias, train one model per cluster **on the neutral samples that fell
into that cluster** (`--gcnv_training_subset_fnp`), publish a **library**, and case-call every sample
against **its own cluster's** model — all in one run. This is the multi-prep panel-of-normals: each
sequencing run / prep forms its own bias cluster and is scored against normals of the same regime.

```bash
# one run: cluster -> per-cluster neutral model -> call everyone against their cluster's model
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref.fasta \
  --gcnv_build_library true --gcnv_training_subset_fnp neutrals.txt --cluster_k 3 \
  --outdir results
# -> results/gcnv_library/{cluster_centroids.tsv, cohort1/…, …} + full call set in integrate/, gcnv/
# publish-only (no calls, reuse later via APPLY LIBRARY): add --gcnv_train_only true
```
*Use when:* the cohort mixes coverage-bias regimes (e.g. sWGA vs gDNA/MDA, or different sequencing
runs) where one model does not fit all. A no-op on single-bias data (everything routes to one
cluster). **Guard:** a cluster carrying fewer than `--gcnv_min_cluster_neutrals` neutrals (default 10)
is skipped with a warning — too few normals to train a stable model, so its samples get no coverage
call. If you see that warning, merge clusters by **lowering `--cluster_k`** or **raising
`--cluster_distance_threshold`** so each cluster carries ≥ 10 neutrals. **QC the clustering before
you pay for the fit — see §5b.**

### 4e. APPLY LIBRARY — match each sample to the nearest cluster and case-call
Match each input sample's coverage profile to the nearest saved cluster centroid, then case-call it
against **that cluster's** frozen model.

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/new_bams --genome_fnp /data/ref.fasta \
  --gcnv_model_library /prior/results/gcnv_library \
  --outdir results
# optional: --cluster_match_max_distance 0.4  (beyond -> 'unassigned' / fallback cohort)
```
*Use when:* you built a library (4d) and want to score new samples with per-cluster models and
automatic assignment. Library layout: `<dir>/cluster_centroids.tsv` + `<dir>/<cluster>/{gcnv-model,
contig-ploidy-model}`.

---

## 5. De-novo cohort clustering (feeding COHORT mode)

gCNV should train only same-bias samples together. If a cohort mixes preps, generate a manifest
first, inspect it, then feed it back:

```bash
# 1) cluster only
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --run_cluster true \
  --run_gcnv false --run_faceaway false --run_hetblock false \
  --run_naivecov false --run_fws false --run_integrate false \
  --outdir results_cluster
# -> results_cluster/cluster/cohort_manifest.tsv

# 2) real run using the manifest
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref.fasta \
  --cohort_manifest_fnp results_cluster/cluster/cohort_manifest.tsv \
  --outdir results
```

---

## 5b. Recommended: QC the clustering **before** you build a library

Both BUILD LIBRARY (4d) and manifest-fed COHORT (§5) hinge on the samples forming clean,
adequately-populated clusters. A cluster carrying fewer than `--gcnv_min_cluster_neutrals`
(default 10) neutrals is **silently dropped** in build-library mode — its samples get no coverage
call. `--gcnv_build_library --gcnv_train_only` will *tell* you this, but only after paying for the
full per-cluster gCNV fit (the expensive half). Check the structure first — it takes minutes and
uses the same `pf_cnv.cluster` normalisation as the real build, so what you see is what you get.

**Tier 1 — cluster-only run (mosdepth only, no genome, no gCNV fit).** This is §5 step 1. Publishes
`cluster/cohort_manifest.tsv` (sample→cluster), `cluster_profile.tsv`, `cluster_centroids.tsv`.
Cross-reference the manifest against your `--gcnv_training_subset_fnp` (neutrals) list and count
neutrals per cluster: **that count is exactly the `gcnv_min_cluster_neutrals` guard.** Any cluster
< 10 neutrals → you know before spending on gCNV.

**Tier 2 — structure diagnostic (`bin/cluster_explore.py`).** Answers "real clusters or a smooth
continuum, and at what k?". Prints ward merge heights, a separation score, and cluster sizes across
a range of k, and optionally cross-tabs against a per-sample metric (e.g. median dCR) to test that
the clustering tracks the coverage problem you care about. The mosdepth `*.regions.bed.gz` are **not
published** (they live in the work dirs), so point `--regions` there:

```bash
python bin/cluster_explore.py \
  --regions 'work/*/*/*.regions.bed.gz' \
  --metric  median_dcr.tsv \
  --kmax 8
```

**Then commit.** Pick a `--cluster_k` / `--cluster_distance_threshold` where every cluster keeps
≥ `gcnv_min_cluster_neutrals` neutrals, and feed that same value into the build so the fit matches
what you validated. If a cluster is short on neutrals, merge clusters by **lowering `--cluster_k`**
or **raising `--cluster_distance_threshold`**.

**Build the library QC-only + reuse it later.** Once tiers 1–2 look clean, run BUILD LIBRARY (4d)
with `--gcnv_train_only true` to publish `${outdir}/gcnv_library/` and stop before case-calling —
this both confirms every cluster trains a stable model *and* leaves you a reusable library to score
later batches with APPLY LIBRARY (4e, `--gcnv_model_library`). Strip it to just the training path
with the line toggles (delbreak rides on `run_integrate`, so turn that off too):

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref.fasta \
  --gcnv_build_library true --gcnv_train_only true \
  --gcnv_training_subset_fnp neutrals.txt --cluster_k 3 \
  --run_faceaway false --run_hetblock false --run_naivecov false \
  --run_fws false --run_integrate false --run_delly false \
  --outdir results_library
# -> results_library/gcnv_library/{cluster_centroids.tsv, cohort1/…}; no calls
```

> **Recommended progression:** tier 1 (will small clusters form?) → tier 2 (is the structure real,
> what k?) → BUILD LIBRARY `--gcnv_train_only` (does every cluster train, and bank the library) →
> APPLY LIBRARY on the real cohort. Each step is cheaper than discovering a degenerate cut halfway
> through a full fit.

---

## 6. Common recipes

| goal | command sketch |
|---|---|
| **Everything, one cohort** | defaults + `--bam_dir --genome_fnp --het_trusted_sites_fnp --outdir` |
| **gCNV only** (fast machinery check) | `--run_faceaway false --run_hetblock false --run_naivecov false --run_fws false --run_integrate false` |
| **Cheap lines only** (no GATK) | `--run_gcnv false` |
| **Panel-of-normals workflow** | TRAIN (4b, `--gcnv_train_only`) → CASE (4c, `--gcnv_model_dir/…`) |
| **Multi-bias / multi-prep PON** | one run: BUILD LIBRARY (4d, `--gcnv_build_library --gcnv_training_subset_fnp neutrals.txt`); or split BUILD (4d `--gcnv_train_only`) → APPLY LIBRARY (4e) to reuse the library on later batches |
| **QC clustering before a library build** | tier 1 `--run_cluster` + tier 2 `bin/cluster_explore.py` → check neutrals-per-cluster ≥ `gcnv_min_cluster_neutrals` (see §5b) |
| **Add structural variants** | `--run_delly true` (needs a genome; standalone `delly/` report) |
| **Subset a messy BAM dir** | `--sample_subset_fnp samples.txt` |

`-resume` reuses completed work across re-runs — but only resume a run that **failed on a task**, not
one that ran out of disk or was killed mid-write (stale symlinks corrupt the cache; start fresh
instead). Machine limits (`max_task_*`, `max_executor_*`) and container images: see
RUNNING_ON_SERVER.md.

---

## 7. Outputs

`outdir/` contains one directory per line that ran:

```
faceaway/  hetblock/  fws/  naivecov/  covscan/  gcnv/  delbreak/  delly/  blocks/  qc/
integrate/    calls.tsv  evidence.tsv  breakpoints.tsv  amplicon_scores.tsv
gcnv_model/   (TRAIN)          gcnv_library/ (BUILD LIBRARY)
pipeline_info/ report|timeline|trace .html
```

- **`integrate/calls.tsv`** — headline decision per sample×gene (final_call, confidence, concordance
  class, copy_estimate, call_source, coverage_qc).
- **`integrate/evidence.tsv`** — long format, one row per line of evidence with its per-line verdict.
- **`integrate/breakpoints.tsv`** — per-junction everted-pair (faceaway) evidence.
- **`integrate/amplicon_scores.tsv`** — collected candidate-amplicon elevation-fraction scores.
- **`blocks/`** — BED6 tracks (gCNV / het / naivecov / delly) on a common coordinate system.
