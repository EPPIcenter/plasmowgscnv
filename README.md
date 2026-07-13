# wgs_cnv_workflow

A generalizable Nextflow (DSL2) pipeline for **_Plasmodium falciparum_ copy-number variation
calling** at drug-resistance loci, combining three orthogonal lines of evidence — coverage
(GATK gCNV), breakpoint/faceaway read pairs, and heterozygosity blocks. Partially ported from
MalariaGEN's Pf8 CNV-calling code, rebuilt config-driven with a local executor and per-process
software environments.

```bash
nextflow run main.nf -profile conda,local --bam_dir /path/to/bams --outdir results
```

- **Full documentation, the evidence truth table, and the coherence-length caveat:**
  [docs/README.md](docs/README.md)
- **Provenance of every ported number and the on-disk ground-truth checks:**
  [docs/METHODS.md](docs/METHODS.md)

Inputs are genome-agnostic: a directory of indexed BAMs (`--bam_dir`) plus a provided
reference FASTA (`--genome_fnp`) for the coverage/het stages. All contig names, gene
coordinates and thresholds live in [conf/params/pf_cnv.config](conf/params/pf_cnv.config) and
the [assets/](assets/) TSVs — nothing is hardcoded in code.
