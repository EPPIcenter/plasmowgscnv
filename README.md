# plasmowgscnv

A Nextflow (DSL2) pipeline for calling **copy-number variation in _Plasmodium falciparum_** from
whole-genome sequencing. It calls duplications at `crt`, `mdr1`, `gch1` and plasmepsin 2/3,
deletions at `hrp2`/`hrp3`, and the chr05/chr07 rearrangement, by combining independent lines of
evidence: read depth, breakpoint read pairs and heterozygosity.

## Quick start (Docker)

You need [Nextflow](https://www.nextflow.io/) ≥ 25.04, Java 17+ and Docker.

```bash
# 1. get the code
git clone https://github.com/EPPIcenter/plasmowgscnv.git
cd plasmowgscnv

# 2. get the images: build ours, pull the pinned GATK
bash docker/build.sh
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

Also online at [eppicenter.github.io/plasmowgscnv](https://eppicenter.github.io/plasmowgscnv/).

| | |
|---|---|
| [How it works](docs/README.md) | the lines of evidence, inputs, how evidence becomes a call |
| [Containers](docker/README.md) | building, pinning and running the container images |
| [Running on a server](docs/RUNNING_ON_SERVER.md) | setting up a large run on a server |
| [Run modes and options](docs/RUN_MODES.md) | options, gCNV modes, cohorts and common recipes |
| [Results guide](assets/results_README.md) | output files and how to read them |
| [Methods](docs/METHODS.md) | methods, thresholds and where they come from |

All parameters and defaults are in [conf/params/pf_cnv.config](conf/params/pf_cnv.config). Gene
coordinates and breakpoints are in [assets/](assets/).

Partly ported from MalariaGEN's
[Pf8 CNV-calling code](https://github.com/malariagen/malariagen-pf8-cnv-calling).

## License

[GPL-3.0](LICENSE). Code and tables adapted from MalariaGEN are under the MIT license; see
[THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md).
