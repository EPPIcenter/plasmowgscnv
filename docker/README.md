# Containers

Two images, one per software family (per-process containers, selected by `-profile docker` /
`-profile singularity`):

| processes | image | why |
|---|---|---|
| GATK gCNV (stages 01 + 03) | `broadinstitute/gatk:4.5.0.0` (`params.container_gatk`) | Ships the full gCNV Python env (`gcnvkernel` + Theano/PyMC). The bioconda `gatk4` package does **not** include this stack, and it is unbuildable on osx-arm64 — so the container is the **only** reliable path for gCNV. Verified: `python -c "import gcnvkernel, theano"` works in this image. |
| pf_cnv Python + samtools/bcftools (faceaway, hetblock, bpcheck, gcnv-aux) | `wgs-cnv/pf_cnv:0.1.0` (built here; `params.container_pf_cnv`) | Small custom image with the pf_cnv package pip-installed, so `python -m pf_cnv.*` works without the host `PYTHONPATH` shim that the conda-local path uses. |

## Build the pf_cnv image

```bash
# from the repo root (build context must be the repo so src/ + envs/ are visible)
docker build -f docker/pf_cnv.Dockerfile -t wgs-cnv/pf_cnv:0.1.0 .
```

Then run with containers:

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /path/bams --genome_fnp /path/ref.fa \
  --cohort_manifest_fnp cohort.tsv \
  --container_pf_cnv wgs-cnv/pf_cnv:0.1.0
```

## Apple Silicon note

`broadinstitute/gatk:4.5.0.0` is linux/amd64; on arm64 Macs it runs under emulation
(`--platform linux/amd64`), which is correct but slow for gCNV ADVI. The `pf_cnv` image builds
natively for arm64. On a linux/amd64 production box both run natively.
