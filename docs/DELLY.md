# Delly structural variants (optional)

Delly finds structural variants from split reads and discordant read pairs. It can locate a breakpoint to
the base, and can see inversions and translocations that the depth lines cannot. **It is a separate
report and never affects `calls.tsv`.**

```bash
nextflow run main.nf -profile docker,local \
  --bam_dir /data/bams --genome_fnp /data/ref/Pf3D7.fasta \
  --run_delly true --outdir results
```

For translocations only, which is much faster, add `--delly_svtype BND`.

## When to use it

- **Good for** unamplified DNA, and for translocations with both ends in unique sequence.
- **Unreliable for sWGA.** Amplification creates many false inversions and duplications. Check
  `swga_artifact_flag` in `delly_summary.tsv`, and ignore Delly for flagged samples.
- **Not useful for junctions inside repeated genes**, such as the chr11/chr13 and chr05/chr07 rRNA
  rearrangements. It misses real events there and reports false ones. Use `delbreak`.
- **Not needed for routine `mdr1` calls.** `delbreak` already finds the chr05–chr13 junction.

## Reading the output

Files are in `results/delly/`:

| file | contents |
|---|---|
| `delly_status.tsv` | one row per sample: `ok`, `no_call_timeout` or `no_call_insufficient_data` |
| `delly_summary.tsv` | counts per sample, and `swga_artifact_flag` with the reason |
| `delly_translocations.tsv` | trusted translocations, with both ends |
| `delly_svs.tsv` | trusted deletions, duplications, inversions and insertions |
| `delly_events.tsv.gz` | every event, trusted or not |
| `delly_recurrent.tsv` | breakpoints seen in many samples; review these with suspicion |
| `vcf/` | the original Delly VCFs |

**Read the status file first.** A sample that timed out has no other output, which is not the same as
having no variants.

**"Trusted"** means the event passed Delly's own filter with at least 2 split reads and 3 read pairs. It
is still not proof:

- In similar genes, reads can map confidently to the wrong copy, so high mapping quality does not rule
  out an artifact.
- Real _P. falciparum_ breakpoints often sit in AT-rich repeats, so a repeat does not rule out a real
  event.

Confirm important events with another method, such as long reads.

## Settings

| parameter | default | |
|---|---|---|
| `delly_svtype` | `ALL` | or one of `DEL`, `INS`, `DUP`, `INV`, `BND` |
| `delly_timeout` | `3h` | time limit per sample; sWGA samples can otherwise run for hours |
| `delly_min_sr`, `delly_min_pe` | 2, 3 | split reads and read pairs needed to be trusted |
| `delly_flag_inv_frac` | 0.20 | flag a sample if inversions exceed this share of its events |
| `delly_recurrence_frac` | 0.05 | list a breakpoint as recurrent above this share of samples |

Delly tasks ask for 16 GB each (much less with `BND`), so memory usually limits how many run at once.
BAMs that name the mitochondrion differently are handled automatically for this step.
