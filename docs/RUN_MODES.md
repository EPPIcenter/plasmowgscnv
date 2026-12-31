# Run modes and options

- [Profiles](#profiles)
- [Turning lines on and off](#turning-lines-on-and-off)
- [Cohorts: grouping samples by library prep](#cohorts-grouping-samples-by-library-prep)
- [gCNV modes](#gcnv-modes)
- [Fws by population](#fws-by-population)
- [Common recipes](#common-recipes)

Most examples use Docker. They also work with Singularity if you add the two `--container_*` paths from
[Containers](../docker/README.md#run-with-singularity--apptainer).

## Profiles

Combine one software profile with `local`, e.g. `-profile docker,local`.

| profile | software comes from |
|---|---|
| `docker` | Docker images |
| `singularity`, `apptainer` | `.sif` images |
| `conda`, `mamba` | `envs/*.yml` ([gCNV needs one extra step](RUNNING_ON_SERVER.md#no-containers-use-conda)) |

## Turning lines on and off

| parameter | default | line |
|---|---|---|
| `--run_gcnv` | true | GATK gCNV read depth |
| `--run_covscan` | true | training-free read depth |
| `--run_naivecov` | true | simple read-depth ratio |
| `--run_faceaway` | true | read pairs at known breakpoints |
| `--run_hetblock` | true | heterozygous blocks |
| `--run_fws` | true | monoclonality; runs only with `--het_trusted_sites_fnp` |
| `--run_microdup` | true | duplications under 1 kb |
| `--run_evertedscan` | true | search for new tandem junctions (report only) |
| `--run_integrate` | true | the final calls; also runs the `hrp2`/`hrp3` deletion line |
| `--run_delbreak_rrna` | true | chr05/chr07 rearrangement; needs `--run_integrate` and full-genome BAMs |
| `--run_delly` | false | [Delly](DELLY.md) structural variants (report only) |
| `--run_cluster` | false | group samples by coverage |

gCNV, hetblock, naivecov, microdup, Fws and Delly need `--genome_fnp`, and are skipped without it.
`integrate` uses whichever lines ran.

## Cohorts: grouping samples by library prep

Different preps (sWGA, unamplified DNA, different sequencing runs) have different coverage patterns.
Samples should be compared only with others like them. With no grouping, all samples form one cohort.

**Let the pipeline group them**, in the same run:

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --run_cluster true --outdir results
```

**Or supply the groups** with `--cohort_manifest_fnp cohorts.tsv`, a tab-separated file:

```
sample	cohort
SAMPLE01	sWGA
SAMPLE02	gDNA
```

### Check the groups first

For a mixed or large cohort, run only the clustering. It is quick and needs no reference:

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --outdir results_cluster \
  --run_cluster true --publish_cluster_mosdepth true \
  --run_gcnv false --run_covscan false --run_naivecov false --run_faceaway false \
  --run_hetblock false --run_fws false --run_microdup false --run_evertedscan false \
  --run_integrate false
```

The groups are in `results_cluster/cluster/cohort_manifest.tsv`. To see whether they are distinct, and
how they change with the number of clusters:

```bash
docker run --rm -v "$PWD":"$PWD" -w "$PWD" plasmowgscnv \
  python bin/cluster_explore.py --regions results_cluster/cluster/mosdepth --kmax 8
```

`--kmax` must be at least 2 below the number of samples.

To change the grouping, set the number of clusters with `--cluster_k`, or the cut height with
`--cluster_distance_threshold` (default 1.85; higher gives fewer clusters). When you are happy, pass the
file to the real run with `--cohort_manifest_fnp`.

Very shallow samples can distort a group. `--cluster_min_median_depth 2` removes samples below 2× from
the whole run and lists them in `cluster/cluster_excluded_samples.tsv`. It is off by default and needs
`--run_cluster true`.

## gCNV modes

| mode | use it when | selected by |
|---|---|---|
| [COHORT](#cohort-the-default) | you have one ordinary cohort | default |
| [TRAIN](#train-train-on-known-normal-samples) | the CNV is common, so a model trained on everyone would learn it as normal | `--gcnv_training_subset_fnp` |
| [CASE](#case-use-a-trained-model) | you already have a model | `--gcnv_model_dir` + `--gcnv_ploidy_model_dir` |
| [BUILD LIBRARY](#build-library-one-model-per-prep) | the CNV is common and preps are mixed | `--gcnv_build_library true` |
| [APPLY LIBRARY](#apply-library-reuse-the-library) | you already have a library | `--gcnv_model_library` |

If several are set, the order is CASE, BUILD LIBRARY, APPLY LIBRARY, TRAIN, COHORT. All of them write
the same output files.

### COHORT: the default

Trains on this run's samples, one model per cohort, then calls them. This is the
[quick start](../README.md#quick-start-docker) command.

### TRAIN: train on known-normal samples

Trains one model on samples without the CNVs of interest, then calls everyone. The list has one sample
per line.

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --gcnv_training_subset_fnp normal_samples.txt \
  --outdir results
```

The model is saved in `results/gcnv_model/`. Add `--gcnv_train_only true` to stop after training.

### CASE: use a trained model

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/new_bams --genome_fnp /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --gcnv_model_dir        results/gcnv_model/gcnv-model \
  --gcnv_ploidy_model_dir results/gcnv_model/contig-ploidy-model \
  --outdir results_new
```

Use the same GATK version that trained the model.

### BUILD LIBRARY: one model per prep

Groups the samples, trains one model per group on that group's normal samples, then calls each sample
with its own group's model.

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --run_cluster true --gcnv_build_library true \
  --gcnv_training_subset_fnp normal_samples.txt \
  --outdir results
```

The library is saved in `results/gcnv_library/`. Add `--gcnv_train_only true` to stop after training.

**Each group needs at least 10 normal samples** (`--gcnv_min_cluster_neutrals`). Smaller groups are
skipped with a warning and get no gCNV calls. [Check the groups first](#check-the-groups-first), and
merge small ones with a lower `--cluster_k`.

Use `--run_cluster`, not `--cohort_manifest_fnp`, if you plan to reuse the library. A supplied manifest
leaves out the cluster profiles that APPLY LIBRARY matches new samples against.

### APPLY LIBRARY: reuse the library

Matches each new sample to the closest group in the library and calls it with that group's model.

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/new_bams --genome_fnp /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --gcnv_model_library results/gcnv_library \
  --outdir results_new
```

Every sample is matched to something by default. Set `--cluster_match_max_distance` to leave out
samples that are not close to any group.

## Fws by population

Fws compares each sample with its population. Pooling distinct populations pushes Fws up, which can let
mixed infections pass as monoclonal. To score each sample within its own population:

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref/Pf3D7.fasta \
  --het_trusted_sites_fnp /data/ref/trusted_snps.bed \
  --fws_meta_fnp meta.tsv \
  --outdir results
```

`meta.tsv` needs the columns `sample` and `population`. Use `--fws_sample_col` and `--fws_group_col` for
other names.

- **Merge small populations yourself.** Small groups push Fws down. Groups under 20 samples
  (`--fws_min_group_size`) are still scored but listed in `WARNINGS`.
- **Samples with no population** are scored against the whole cohort and listed in `WARNINGS`.

## Common recipes

Add these to the [quick start](../README.md#quick-start-docker) command.

| goal | add |
|---|---|
| run only some samples | `--sample_subset_fnp samples.txt` |
| skip GATK, for a faster run (more duplications will be tentative) | `--run_gcnv false` |
| add structural variants | `--run_delly true` |
| continue a stopped run | `-resume` |
| gCNV only | `--run_covscan false --run_naivecov false --run_faceaway false --run_hetblock false --run_fws false --run_microdup false --run_evertedscan false --run_delbreak_rrna false` |
