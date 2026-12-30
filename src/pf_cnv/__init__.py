"""pf_cnv: composable modules for Plasmodium falciparum CNV calling.

Each line of evidence is an independent module, including:

* faceaway  -- everted / same-direction read-pair proportions at curated breakpoints
* hetblock  -- contiguous ~0.5-VAF blocks in a monoclonal haploid (a duplication signal)
* naivecov  -- cohort-relative coverage ratios
* genotype  -- rule-based genotyper over GATK gCNV output (gCNV itself runs in the workflow)

integrate combines them into final calls. Support modules include exclude (core-genome BED),
bpcheck (breakpoint-file validation), blockbed (block BED schema) and coords (coordinate rules).

Paths and gene coordinates are passed in by the caller: the Nextflow workflow reads them from
conf/params/pf_cnv.config and the assets/ TSVs.
"""
