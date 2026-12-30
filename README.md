# plasmowgscnv

A Nextflow (DSL2) pipeline for calling **copy-number variation in _Plasmodium falciparum_** from
whole-genome sequencing. It calls duplications at `crt`, `mdr1`, `gch1` and plasmepsin 2/3, and
deletions at `hrp2`/`hrp3`, by combining independent lines of evidence: read depth, breakpoint read
pairs and heterozygosity.

## Quick start (Docker)

You need [Nextflow](https://www.nextflow.io/) ≥ 24.04.2, Java 17+ and Docker.

```bash
# 1. get the code
git clone git@github.com:EPPIcenter/plasmowgscnv.git
cd plasmowgscnv

# 2. get the images: build ours, pull the pinned GATK
docker build -f docker/pf_cnv.Dockerfile -t plasmowgscnv:0.1.0 .
docker pull --platform linux/amd64 broadinstitute/gatk:4.5.0.0

# 3. run
nextflow run main.nf -profile docker,local \
  --bam_dir               /data/bams \
  --genome_fnp            /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --outdir                results
```

Calls are in `results/integrate/calls.tsv`. Check `results/WARNINGS` for samples that could not be
processed. `results/README.md` explains every output file.

## Documentation

| | |
|---|---|
| [docs/README.md](docs/README.md) | how it works, inputs, how evidence becomes a call |
| [docker/README.md](docker/README.md) | building, pinning and running the container images |
| [docs/RUNNING_ON_SERVER.md](docs/RUNNING_ON_SERVER.md) | setting up a large run on a server |
| [docs/RUN_MODES.md](docs/RUN_MODES.md) | options, gCNV modes, cohorts and common recipes |
| [assets/results_README.md](assets/results_README.md) | output files and how to read them |
| [docs/METHODS.md](docs/METHODS.md) | methods, thresholds and where they come from |

All parameters and defaults are in [conf/params/pf_cnv.config](conf/params/pf_cnv.config). Gene
coordinates and breakpoints are in [assets/](assets/).

Partly ported from MalariaGEN's
[Pf8 CNV-calling code](https://github.com/malariagen/malariagen-pf8-cnv-calling).
