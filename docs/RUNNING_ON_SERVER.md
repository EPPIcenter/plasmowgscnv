# Running on a server

Setting up a large run on one multi-core Linux machine. For all the options, see
[RUN_MODES.md](RUN_MODES.md).

## 1. What you need

- Nextflow ≥ 24.04.2 and Java 17+
- Docker, Singularity or Apptainer (or [conda](#no-containers-use-conda))
- a directory of **full-genome** BAMs, each with a `.bai`
- the reference FASTA the BAMs were mapped to
- a BED or VCF of trusted biallelic SNPs, for Fws

```bash
git clone git@github.com:EPPIcenter/plasmowgscnv.git
cd plasmowgscnv
```

## 2. Index the reference

The `.fai` and `.dict` must sit beside the FASTA. `Pf3D7.fasta` needs `Pf3D7.fasta.fai` and
`Pf3D7.dict`:

```bash
samtools faidx Pf3D7.fasta
```

```bash
samtools dict Pf3D7.fasta -o Pf3D7.dict
```

## 3. Get the software

### Containers (recommended)

```bash
docker build -f docker/pf_cnv.Dockerfile -t plasmowgscnv:0.1.0 .
```

```bash
docker pull --platform linux/amd64 broadinstitute/gatk:4.5.0.0
```

Keep GATK at 4.5.0.0. See [docker/README.md](../docker/README.md) for the reason, and for checking the
images and Singularity/Apptainer.

### No containers: use conda

Nextflow builds most environments from `envs/*.yml`. GATK gCNV is the exception: the conda `gatk4`
package lacks the Python module it needs (`gcnvkernel`). Build that environment once, on x86 Linux:

```bash
bash envs/build_gatk_gcnv_conda_env.sh
```

It prints the environment's path. Pass it to the run with
`-profile conda,local --conda_gatk /path/to/envs/pf_cnv_gatk_gcnv`.

## 4. Set the machine limits

Save as `server.config`. This example is for 48 CPUs and 250 GB:

```groovy
params {
    max_task_cpus       = 16        // most CPUs for one task
    max_task_memory     = 64.GB     // most memory for one task
    max_executor_cpus   = 46        // total CPUs for the run
    max_executor_memory = 240.GB    // total memory for the run
}
```

Failed tasks retry with more memory, up to these limits.

## 5. Test on a few samples

List 5–10 samples, one per line, and run only those:

```bash
nextflow run main.nf -profile docker,local -c server.config \
  --bam_dir               /data/bams \
  --sample_subset_fnp     test_samples.txt \
  --genome_fnp            /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --outdir                results_test
```

This checks the setup, not the calls. The depth lines need many more samples to be reliable, and with only
a few they can miss real duplications.

## 6. Run everything

```bash
nextflow run main.nf -profile docker,local -c server.config -resume \
  --bam_dir               /data/bams \
  --genome_fnp            /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --run_cluster           true \
  --outdir                results
```

`--run_cluster true` groups samples with similar coverage, which matters if they come from more than
one library prep. If you already know the groups, use `--cohort_manifest_fnp` instead. See
[cohorts](RUN_MODES.md#cohorts-grouping-samples-by-library-prep).

When it finishes, read `results/WARNINGS`, then `results/integrate/calls.tsv`.

## Troubleshooting

| problem | what to do |
|---|---|
| The run stopped partway | Fix the cause and re-run the same command with `-resume`. |
| It ran out of disk space or was killed while writing | Start again without `-resume`. Partly written files can otherwise be reused. |
| GATK or Delly reports a contig missing from the reference | `--genome_fnp` must contain every contig in the BAM headers. See [Inputs](README.md#inputs). |
| `No module named 'gcnvkernel'` | You are using the plain conda GATK environment. Build the one in [step 3](#no-containers-use-conda). |
| `plasmowgscnv` image not found | Build it on this machine ([step 3](#3-get-the-software)). It is not on a public registry. |
| A task ends with exit code 137 | It ran out of memory. Raise `max_task_memory`, or lower `max_executor_cpus` to run fewer tasks at once. |
| A BAM is listed in `WARNINGS` as unreadable | The file is damaged. Re-create it; retrying will not help. |
| Delly runs for hours | Expected on sWGA samples. Each is stopped after `--delly_timeout` (3 h) and listed in `WARNINGS`. |
