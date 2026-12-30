# The plasmowgscnv image: the pf_cnv Python package plus the samtools/bcftools/mosdepth it calls.
# GATK gCNV and Delly run from their own upstream images; see docker/README.md.
#
# Build from the repo root:
#   docker build -f docker/pf_cnv.Dockerfile -t plasmowgscnv:0.1.0 .
FROM mambaorg/micromamba:1.5.8

COPY --chown=$MAMBA_USER:$MAMBA_USER envs/pf_cnv.yml /tmp/pf_cnv.yml
RUN micromamba install -y -n base -f /tmp/pf_cnv.yml && micromamba clean -a -y

# install the pf_cnv package itself
ENV PATH=/opt/conda/bin:$PATH
COPY --chown=$MAMBA_USER:$MAMBA_USER pyproject.toml /opt/pf_cnv/pyproject.toml
COPY --chown=$MAMBA_USER:$MAMBA_USER src /opt/pf_cnv/src
RUN python -m pip install --no-deps /opt/pf_cnv

# sanity: the package imports, htslib tools resolve, and `ps` exists (Nextflow needs it)
RUN python -c "import pf_cnv, pysam, pandas, numpy, scipy, plasgenomicsutils" && samtools --version | head -1 && ps --version
