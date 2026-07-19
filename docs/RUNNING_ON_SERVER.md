# Running the pipeline on a server (~400 samples)

A practical runbook for a single multi-core Linux box (the local executor). Assumes **full-genome
BAMs** (not core-filtered — see the hrp caveat in [METHODS.md](METHODS.md)).

## 0. What you need on the server

| requirement | notes |
|---|---|
| **Nextflow ≥ 24.04.2** | `curl -s https://get.nextflow.io | bash`, or a conda env (`mamba create -n nf nextflow`) |
| **Java 17** | for Nextflow / GATK (bundled if you use the GATK container) |
| **A container runtime** | **Singularity/Apptainer** (typical on HPC) **or Docker**. Needed for GATK gCNV (see §3). |
| **git** | to clone this repo |
| the **full-genome BAMs** + `.bai` indexes | one directory |
| the **reference FASTA** + `.fai` + `.dict` | must be a *superset* of the BAM header contigs |
| the **trusted het-sites** BED | e.g. `immrse_uganda_snps.bed` (for hetblock + Fws) |

`call_regions.tsv`, breakpoints, and region-classification assets are already in the repo (`assets/`).

## 1. Get the code

```bash
git clone <this repo> wgs_cnv_workflow && cd wgs_cnv_workflow
git checkout develop
```

## 2. Prepare the reference indexes (once)

```bash
samtools faidx ref.fasta                                   # -> ref.fasta.fai
gatk CreateSequenceDictionary -R ref.fasta                 # -> ref.dict  (or picard)
# the pipeline derives ref.dict by stripping .fa/.fasta; make sure ref.dict sits beside ref.fasta
```

The genome **must contain every contig in the BAM headers** or GATK fails its sequence-dictionary
check. If the BAMs are Pf3D7-only, use a Pf3D7-only FASTA; if they were aligned to a combined
reference, use that combined FASTA.

## 3. Software: containers (recommended on Linux)

GATK gCNV needs the `gcnvkernel`/Theano stack, which is only reliable from the official image.
On a Linux/amd64 server this runs **natively** (fast — none of the arm64 emulation slowness).

```bash
# GATK image (has gcnvkernel baked in)
singularity pull docker://broadinstitute/gatk:4.5.0.0     # -> gatk_4.5.0.0.sif
# or: docker pull broadinstitute/gatk:4.5.0.0

# pf_cnv image (our Python steps + samtools/bcftools/mosdepth), built from the repo
docker build -f docker/pf_cnv.Dockerfile -t wgs-cnv/pf_cnv:0.1.0 .
# for singularity: docker build ... then `singularity build pf_cnv.sif docker-daemon://wgs-cnv/pf_cnv:0.1.0`
```

> The pf_cnv image includes `procps` (`ps`) — Nextflow needs it to collect task metrics; without
> it every task in that image fails with `Command 'ps' required by nextflow ... cannot be found`.
> If you built the image before this note, rebuild it (`docker build ...`) to pick up `ps`.

Then run with `-profile singularity,local` (or `docker,local`) and point the container params at
your images:

```
--container_gatk   <path>/gatk_4.5.0.0.sif        (or broadinstitute/gatk:4.5.0.0 for docker)
--container_pf_cnv <path>/pf_cnv.sif              (or wgs-cnv/pf_cnv:0.1.0 for docker)
```

*Conda alternative:* `mamba env create -f envs/pf_cnv.yml` (+ `gatk.yml`, `delly.yml`) and use
`-profile conda,local`. On **Linux** the bioconda `gatk4` package often includes a working
gcnvkernel, so gCNV *may* run under conda — **test `DetermineGermlineContigPloidy` on ~5 samples
first**; if it errors with `ModuleNotFoundError: gcnvkernel`, use the container for GATK.

## 3b. Optional: run only a subset of the BAMs

If the directory holds extra/QC-failed BAMs, pass a 1-column file of the samples to run
(`--sample_subset_fnp samples.txt`). Each line is reduced to the id token before the first `.`,
so any of these formats work:

```
8025874502
8025874502.*
8025874502.sorted.bam
```

Only matching samples go through the pipeline; everything else in `bam_dir` is ignored.

## 4. The cohort manifest (optional)

gCNV trains **per cohort** (only same-bias samples together). The manifest is a TSV with a header:

```
sample	cohort
PfXX001	sWGA
PfXX002	sWGA
...
```

**If you omit `--cohort_manifest_fnp`, all samples form a single `all` cohort** — fine when the
400 are one prep. If they mix preps/projects, first run the **de-novo coverage-bias clustering**
to generate the manifest, then feed it back in:

```bash
nextflow run main.nf -profile singularity,local \
  --bam_dir /data/bams --run_cluster true \
  --run_faceaway false --run_hetblock false --run_gcnv false \
  --run_naivecov false --run_fws false --run_integrate false \
  --outdir results_cluster
# -> results_cluster/cluster/cohort_manifest.tsv  (inspect, then use as --cohort_manifest_fnp)
```

## 5. Set machine limits (48 CPU / 250 GB)

Create `server.config` (or pass `--max_task_*` on the CLI):

```groovy
params {
    max_task_cpus       = 16       // per-task ceiling
    max_task_memory     = 64.GB    // per-task ceiling (GermlineCNVCaller is the heavy one)
    max_executor_cpus   = 46       // leave 2 cores for the OS / Nextflow
    max_executor_memory = 240.GB   // leave headroom
}
```

Add `-c server.config` to the run. The `resourceLimits` model clamps every task to the smaller of
its per-task ceiling and the executor pool, and retries with more resources on failure.

## 6. Recommended run order

**Smoke test first** (5–10 samples, a 1-cohort manifest) end-to-end to confirm containers,
reference, and a real gCNV call, *then* the full 400.

Full run:

```bash
nextflow run main.nf -profile singularity,local -c server.config -resume \
  --bam_dir            /data/full_genome_bams \
  --genome_fnp         /data/ref/ref.fasta \
  --cohort_manifest_fnp /data/cohort_manifest.tsv \
  --het_trusted_sites_fnp /data/immrse_uganda_snps.bed \
  --container_gatk     /data/img/gatk_4.5.0.0.sif \
  --container_pf_cnv   /data/img/pf_cnv.sif \
  --outdir             results
```

This runs every line: faceaway, hetblock (Fws-gated), Fws, naivecov, gCNV (+ genotype), delbreak,
and the truth-table `integrate`, which writes four tidy tables to `results/integrate/`:
`calls.tsv` (headline decision per sample×gene), `evidence.tsv` (long-format, one row per line of
evidence), `breakpoints.tsv` (per-junction everted-pair evidence), and `amplicon_scores.tsv`
(collected candidate-amplicon scores). Toggle any line off with `--run_<x> false`. `-resume`
reuses completed work if you re-run.

Outputs: `results/{faceaway,hetblock,fws,naivecov,gcnv,integrate,delbreak}/…` plus
`results/pipeline_info/{report,timeline,trace}*.html` for resource profiling.

## 7. If you want to stage it

The cheap lines (faceaway / hetblock / fws / naivecov / delbreak) finish quickly and don't need
GATK. You can run them first (`--run_gcnv false`) to validate everything, then a second run with
only gCNV (`--run_faceaway false … --run_gcnv true`), and a final `integrate`-only pass. `-resume`
makes this seamless.
