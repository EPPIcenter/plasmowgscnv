# covscan — model-free coverage-scan CNV evidence (`src/pf_cnv/covscan.py`)

covscan is the second read-depth line, running alongside GATK-gCNV. It shares no machinery with
it: no HMM, no trained model, no panel of normals. It slides windows over mosdepth coverage,
builds a null from the cohort's own quiet samples, and scores each locus as a z against that null.

It exists because gCNV's model is both its strength and its failure mode. A trained model needs a
training set, penalises segments whose copy number is not 1, and — measured on this project — its
bias factors erased the Uganda CRT duplications at n=374. covscan has no model to mis-train, so
when the two agree the call rests on two genuinely different mechanisms; when they disagree, the
disagreement is informative rather than an averaging problem.

**covscan is a confirming line, not a replacement.** On the head-to-head, the union with gCNV adds
no duplication sensitivity, and the two disagree on 7 of 374 samples. Its value is corroboration
and its own de-novo discovery pass, not extra recall.

---

## How a call is produced

1. **Windows.** mosdepth over fixed windows (`covscan_window_size`, 500 bp). Windows may overlap
   (`covscan_window_step`) to buy breakpoint resolution; overlap is a separate mosdepth pass.
2. **Normalise.** Per-window log2 ratio to the cohort median. Zero-coverage windows are floored at
   `covscan_zero_floor_ratio` (0.05) — before that floor existed, `normalise()` read a complete
   deletion as *average* coverage and hrp3 recall sat far below its true 98%.
3. **GC correction** (`covscan_gc_correct`), per sample, before grouping and before the baseline —
   the trend is per-sample so it has to come off per-sample.
4. **Prep groups.** Coverage bias is a property of the library prep, so everything below happens
   *within* a group from the clustering manifest. Pooling WGA and sWGA makes prep membership the
   dominant signal and the scan fires on it. Groups under `covscan_min_group_n` (20) are pooled.
5. **The null.** Reference samples are the quiet ones — selected on **dispersion, not CNV status**
   (`covscan_ref_max_disp` 0.35). Their spread defines the null; a sample's z is its distance from
   it.
6. **Two independent calling lines**, both emitted per (sample, gene):
   - the **footprint line** (`call`) — aggregate z over a catalogued breakpoint footprint;
   - the **segment line** (`segment_call`) — an unsupervised sliding-window scan that owes nothing
     to the footprint catalogue.

`call = ambiguous` means covscan could not separate the event from its background. It **blocks**
rather than abstains: `ambiguous` is weaker than `no_call` and must not read as a confident
negative downstream.

---

## covscan reports its own reliability, and integrate honours it

Unlike every other line integrate consumes, covscan self-reports whether it should be believed:

| column | meaning |
|---|---|
| `covscan_qc` | `pass` / `marginal` / `noisy` — the sample's own dispersion tier |
| `null_quality` | `full` / `provisional` / `unusable` / `rescued` — the group's null |
| `null_weight` | continuous, `n_reference / covscan_null_full_n` (100), capped at 1 |
| `null_source` | `own`, `own:no_donor`, or `rescued:<donor>:r=<corr>` |

`integrate` admits covscan only at `covscan_qc ∈ {pass, marginal}` **and**
`null_weight >= covscan_min_null_weight` (0.8). Honouring it is not optional: ungated, covscan
sits at 67% PPV with every one of its 17 CRT false positives outside the pass tier; gated it runs
91–100%.

The gate is on the continuous weight rather than the `full` tier because the tier's bar is
unreachable for an entire library-prep class — an sWGA group always falls back to
`covscan_ref_min_n` (50), which sits *below* `covscan_null_full_n` (100), so it is permanently
`provisional` however large it grows.

**Each method is gated by its own tier, then unioned with gCNV** — that beats lowering covscan's z
threshold to compensate.

### The gate costs 23–45% of known positives, and that loss is not recoverable

This was tested rather than assumed. Within the excluded tier alone, covscan's AUC is 0.56–0.78
against 0.98–1.00 admitted, and PPV at the production threshold is 11–18% against 70–86%. A
threshold sweep never reaches trustworthy precision — the best cell is MDR1 at `z >= 15`, 53% PPV
for 16% recall. Excluded positives are *attenuated*, not merely noisier: median copy ratio 1.52
against 2.59 for admitted ones.

So the gate stays, and excluded samples are not dropped silently — **every sample rides along in
`covscan_track.tsv.gz` with its `covscan_qc`**, so a reviewer with a locus in mind can still look.
The gate blocks calling, not looking.

---

## Small-cohort rescue

gCNV never asks a small cohort to build its own reference: `gcnv_model_dir` case-calls against a
panel trained elsewhere, and its size floor gates *training*. covscan rebuilds its null from the
run's own samples every time, so a small prep group is penalised twice — and the second penalty is
the one that is easy to miss.

Reference samples are selected on dispersion, not CNV status. In a 29-sample group where 21 carry
the same duplication, **70% of the "references" are carriers**, the null centre sits at carrier
level, and it suppresses exactly the signal being scored. That is not low power; it is a null
pointed at the wrong place, and no threshold tuning fixes it.

A group with fewer than `covscan_ref_min_n` references therefore borrows the reference samples of
the most similar well-powered group (`covscan_rescue_small`, default **on**).

| | control cohort, MDR1, 56 of 1,872 samples rescued |
|---|---|
| contaminated group, own null | 1/21 carriers, 0 FP, 0 admissible |
| same group, borrowed null (r=0.83) | **11/21**, 0 FP, 23 admissible |
| second group, own null | 2/2 carriers, 11 FP |
| same group, borrowed null (r=0.78) | 2/2, **4 FP** |
| whole cohort | TP 178 → 188, FP 154 → **147** |

Three properties are load-bearing, each found by getting it wrong first:

- **One-directional.** The donor's own null never sees the recipient's samples. Verified, not
  assumed: the donor's 1,009 samples come back bit-identical (0 call flips, max |Δz| 0.000), where
  a symmetric merge flipped 19 of its calls.
- **Similarity is measured pre-GC, on the same centroid the clustering uses.** GC correction
  removes much of what makes two prep groups resemble each other; measured after it, a pair the
  clustering scores at 0.82 reads 0.45 and the best rescue candidate is silently skipped.
- **The floor is mandatory** (`covscan_rescue_min_similarity`, 0.7). A deliberately wrong donor
  (centroid r < 0) inflated every z in the recipient — its *negatives* landed at z 9.9 — while its
  threshold-free AUC looked *better* than the good donor's. AUC is the wrong lens when calling
  happens at a fixed threshold. Even a marginal match at r=0.65 gained only false positives.

Rescued rows carry `null_source`, `null_quality = rescued`, a `null_weight` capped at
`covscan_rescue_weight_cap` (0.9 — above integrate's gate on purpose, so the evidence is admissible
*and* flagged), **`z_own` beside the rescued `z`** so you can see what borrowing changed, and a
`covscan_rescued_null` token in integrate's `call_source`.

### When no group in the run is similar enough

`null_source` reads `own:no_donor`, and those samples are **uncallable, not negative**. Forcing the
best available donor was measured across three cohorts on the seven groups that qualify (~159
samples, 18 known positives): **+1 true positive for +34 false ones**. Worst case, a group went
2 TP / 0 FP to 3 TP / 17 FP against a donor at r=0.57.

Note their own null is frequently *not* wrong — one such group scores 2 of its 3 known CRT carriers
at zero false positives. What excludes them is the admission weight. They stay in the track.

---

## De-novo discovery, and how to work the carrier table

Discovery runs **its own, finer scan** (`covscan_discover_tiles` 15, `covscan_discover_min_span`
12,000) rather than reusing the calling windows, and reports footprints recurrent across the
cohort. It recovers 77–86% of known carriers at catalogued loci.

Two outputs, and they are meant to be joined:

- `covscan_discovered.tsv` — one row per **candidate** locus.
- `covscan_discovered_carriers.tsv` — long format, one row per **candidate × carrier**.

**Join on `candidate_id`**, which is `chrom:start-end:direction`.

```
candidate_id  chrom  start  end  direction  gene_body  novelty
              sample  cohort  carrier_z  carrier_cr  carrier_l2r
```

### Working the table

**Start at `carrier_z >= 6`.** It is a flat, non-fitted rule worth roughly +10 points of carrier
PPV at 76–98% recall across CRT, hrp3, MDR1 and plasmepsin2. Un-refined, a candidate's carrier list
runs about 57–61% PPV; the cut is the cheapest improvement available.

**`carrier_cr` is directional.** A *deletion* carrier is strong when its copy ratio is **low** —
score deletions on `1/cr`. Scoring hrp3 on raw `cr` reads AUC 0.127, i.e. almost perfectly
backwards. This is the easiest thing in the whole table to get wrong.

**Both `z` and `cr` are emitted because which one wins is locus-dependent:** copy ratio wins where
the candidate span matches the event (CRT, AUC 0.949 against z's 0.734), z wins where the candidate
span is much wider than the event (MDR1 0.779 against 0.606). Requiring both is better still, but
a `cr` cut is fitted per locus in a way the flat `z >= 6` is not.

**`n_paralog_genes` on the candidate row is an artifact *hint*, not a filter.**

### Identifying artifact candidates

Signal strength does **not** flag artifacts — a strong carrier list is not a real one. What flags
them is **recurrence across independent cohorts at the same carrier fraction**, together with
paralog overlap (48% in suspect candidates against 9% baseline). Two deletion candidates recur in
all four cohorts and should be treated as artifacts until shown otherwise:
`Pf3D7_14_v3:3,132,589-3,148,589` and `Pf3D7_03_v3:122,630-138,130`.

Discovery cannot see the Uganda CRT duplication (it reaches 1.3% of segments against a 5% floor)
and no candidate reaches the gene body for CRT or hrp2 — consistent with both being known
discovery failures. Discovery thresholds are deliberately **not** retuned for carrier quality:
they decide which *loci* are found, which is a different question with a different optimum, and
carrier refinement now has its own table.

---

## The per-window track

`covscan_track.tsv.gz` carries a per-window dCR-analogue for plotting, the direct counterpart to
gCNV's denoised-copy-ratio table:

```
sample  cohort  covscan_qc  chrom  start  end  cr  l2r  l2r_smooth  z_win
```

Scoped by default to the call regions ± `covscan_fine_pad`, which is what a locus plot needs —
2,415 windows, about **63 MB gzipped at 1,872 samples**. Widen it with
`covscan_emit_track_bed_fnp`, or take the whole scanned genome with `covscan_emit_track_genome`
(that is n_samples × n_windows rows, ~77 M at 1,872 samples).

---

## Outputs

| file | contents |
|---|---|
| `covscan_loci.tsv` | one row per sample × gene: footprint `call` + `segment_call`, `z`/`z_own`, `cn_est`, and the QC quartet (`covscan_qc`, `null_quality`, `null_weight`, `null_source`) |
| `covscan_segments.bed` | de-novo segment calls as BED |
| `covscan_samples.tsv` | per-sample dispersion, reference membership, QC tier, null provenance, coverage class, subtelomere integrity |
| `covscan_coverage_class.tsv` | per-sample `uniform` / sWGA classification (lag-1 autocorrelation) |
| `covscan_track.tsv.gz` | per-window track, above — **includes QC-excluded samples** |
| `covscan_discovered.tsv` | de-novo recurrent candidate loci |
| `covscan_discovered_carriers.tsv` | candidate × carrier long table, above |

---

## Known limits

- **hrp2 is not usable.** On the hrp benchmark its deletion line runs PPV ~5% at hrp2 against ~81%
  at hrp3 (subtelomere-adjacent coverage noise). integrate is built so hrp2's error rate cannot
  manufacture a deletion call — every branch it can reach resolves to `no_call`. Corroborated
  externally: of covscan's 6 hrp2-only deletion calls on samples shared with Pf8, Pf8's *uncurated*
  coverage line says 0 on all six.
- **covscan is blind to low-copy-fraction events, by design.** Against Pf8's independent calls its
  misses are marginal-magnitude, not noise: median `cn_est` 1.25 at GCH1 and 1.15 at MDR1, against
  2.21 and 2.45 for agreements, and the segment line fires on *none* of them. This is the same
  property that produces zero covscan-only calls at MDR1 and plasmepsin2 across 1,167 shared
  samples — the precision and the blind spot are one design decision. A minority-clone tier was
  considered and **declined** as not worth the complexity.
- **Discovery cannot see CRT-type events** (above).
- **Config surface is complete as of 2026-08-31.** The 23 previously CLI-only flags are now
  Nextflow params (`covscan_null_full_n`, `covscan_svd_mode`, `covscan_qc_max_disp`,
  `covscan_min_callable_frac`, `covscan_discover_min_frac`, …), all at their Python defaults so
  surfacing them changed no output. Only `--emit-windows` remains CLI-only: it adds an output file,
  so it needs an output declaration rather than just a flag.

## Key parameters

| param | default | note |
|---|---|---|
| `covscan_window_size` | 500 | overlap via `covscan_window_step` needs a fresh mosdepth pass |
| `covscan_z_call` | 4.0 | calling threshold |
| `covscan_ref_max_disp` | 0.35 | reference selection — dispersion, **not** CNV status |
| `covscan_ref_min_n` | 50 | below this a group is a rescue candidate |
| `covscan_min_null_weight` | 0.8 | integrate's admission gate |
| `covscan_null_full_n` | 100 | denominator of `null_weight` — sits **above** `covscan_ref_min_n` (50), which is why every sWGA group reads `provisional` |
| `covscan_min_group_n` | 20 | smaller groups are pooled |
| `covscan_rescue_small` | `true` | small-cohort rescue |
| `covscan_rescue_min_similarity` | 0.7 | donor centroid correlation floor — mandatory |
| `covscan_rescue_min_donor_ref` | 100 | a donor must be well-powered itself |
| `covscan_rescue_weight_cap` | 0.9 | borrowed null never reads as a native full one |
| `covscan_discover_tiles` | 15 | discovery's own finer scan |
| `covscan_discover_min_span` | 12000 | |
| `covscan_gc_correct` | `true` | |
| `covscan_zero_floor_ratio` | 0.05 | complete deletions must not read as average |

See also: [METHODS.md](METHODS.md) for provenance of the hardcoded numbers,
[HETBLOCK_DETECTION.md](HETBLOCK_DETECTION.md) for the orthogonal allele-frequency line, and
`assets/results_README.md` for the short version published into each results directory.
