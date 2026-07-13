"""pf_cnv: composable modules for Plasmodium falciparum CNV calling.

Three orthogonal lines of evidence, each an independent module:

* coverage  -- GATK gCNV (driven from the Nextflow workflow, not this package)
* faceaway  -- everted / same-direction read-pair proportions at curated breakpoints
* hetblock  -- contiguous ~0.5-VAF blocks in a monoclonal haploid (a duplication signal)

plus support modules: bpcheck (breakpoint-file validation), exclude (core-genome BED),
integrate (truth-table logic), pon (panel-of-normals recurrence filter), genotype
(rule-based gCNV genotyper).

No path, contig name, gene coordinate, or threshold is hardcoded in this package; every
such value is passed in by the caller (the Nextflow workflow reads them from
config/pf_cnv.config and the assets/ TSVs).
"""

__version__ = "0.1.0"
