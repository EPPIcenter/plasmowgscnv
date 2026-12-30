# Container images

The pipeline uses three images. Each process picks its own, so you never start a container yourself.

| image | used for | how to get it | parameter |
|---|---|---|---|
| `plasmowgscnv:<version>` | this repo's Python tools, samtools, bcftools, mosdepth | build it (below) | `--container_pf_cnv` |
| `broadinstitute/gatk:4.5.0.0` | GATK gCNV | pull | `--container_gatk` |
| `quay.io/biocontainers/delly:1.2.6--hb7e2ac5_0` | Delly, only with `--run_delly true` | pulled automatically | `--container_delly` |

## Get the images

From the repo root:

```bash
bash docker/build.sh
```

```bash
docker pull --platform linux/amd64 broadinstitute/gatk:4.5.0.0
```

`build.sh` tags the image with the pipeline version, which is the name the pipeline looks for, and with
`latest`. Extra options go to `docker build`, e.g. `bash docker/build.sh --platform linux/amd64`.

Check that both work. Each command should print `ok`:

```bash
docker run --rm plasmowgscnv python -c "import pf_cnv, plasgenomicsutils; print('ok')"
```

```bash
docker run --rm --platform linux/amd64 broadinstitute/gatk:4.5.0.0 python -c "import gcnvkernel; print('ok')"
```

## Run with Docker

These image names are the defaults, so `-profile docker,local` is all you need:

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir               /data/bams \
  --genome_fnp            /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --outdir                results
```

If you tag the image differently, pass the name, e.g. `--container_pf_cnv myrepo/plasmowgscnv:mytag`.

## Keep GATK at 4.5.0.0

**Do not upgrade GATK casually.** gCNV results can change between releases, and this pipeline has
been validated with 4.5.0.0. To confirm you have the same image:

```bash
docker image inspect broadinstitute/gatk:4.5.0.0 --format '{{index .RepoDigests 0}}'
```

```
broadinstitute/gatk@sha256:8a29403b528a417cd1630c33affe82726019788e24e4dfe00e2586c6b4195e9f
```

If you do change the version, compare calls on samples you know, and update `container_gatk` and
[envs/gatk.yml](../envs/gatk.yml) together.

## Run with Singularity / Apptainer

Build one `.sif` file per image:

```bash
singularity pull docker://broadinstitute/gatk:4.5.0.0
```

```bash
singularity build plasmowgscnv.sif docker-daemon://plasmowgscnv:latest
```

The first command writes `gatk_4.5.0.0.sif`. The second needs Docker on the same machine. If the
server has none, build elsewhere and copy the `.sif` across. Then point the pipeline at the files:

```bash
nextflow run main.nf -profile singularity,local \
  --bam_dir               /data/bams \
  --genome_fnp            /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --container_gatk        /data/img/gatk_4.5.0.0.sif \
  --container_pf_cnv      /data/img/plasmowgscnv.sif \
  --outdir                results
```

## When to rebuild

| you changed | rebuild `plasmowgscnv`? |
|---|---|
| `envs/pf_cnv.yml` or the Dockerfile | yes |
| the pipeline version | yes, because the image name includes it |
| Python code in `src/` | not for Docker, which mounts `src/` from the repo. Yes for Singularity |
| Nextflow files or config | no |

- **Changing an image name re-runs its tasks.** Nextflow's `-resume` cache includes the container
  name. To resume a run started with another name, pass that name with `--container_pf_cnv`.
- **Images match the CPU they were built on.** An image built on an Apple Silicon Mac will not run
  natively on an x86 server. Build on the server, or add `--platform linux/amd64`.
- **On Apple Silicon, GATK runs under emulation.** It works, but gCNV is slow.
