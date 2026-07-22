#!/usr/bin/env bash
#
# Build a conda/mamba env that can run GATK gCNV WITHOUT a container.
#
# WHY THIS EXISTS
#   envs/gatk.yml installs only the gatk4 CLI. That is enough for the non-gCNV GATK
#   tools (CollectReadCounts, PreprocessIntervals, ...), but the gCNV steps
#   (DetermineGermlineContigPloidy, GermlineCNVCaller) additionally import the
#   `gcnvkernel` Python package. gcnvkernel is NOT on conda or PyPI -- it ships inside
#   GATK as `gatkPythonPackageArchive.zip` and must be pip-installed on top of a pinned
#   Python-3.6 / Theano / PyMC stack. Without it you get, mid-run:
#       ModuleNotFoundError: No module named 'gcnvkernel'
#   This script layers that stack onto a gatk4 env using GATK's OWN bundled conda spec
#   (`gatkcondaenv.yml`), so the fragile pins are always correct for the GATK version
#   -- we never guess them.
#
# USAGE
#   bash envs/build_gatk_gcnv_conda_env.sh [ENV_NAME] [GATK_VERSION]
#     ENV_NAME      conda env name to create   (default: pf_cnv_gatk_gcnv)
#     GATK_VERSION  must match envs/gatk.yml    (default: 4.5.0.0)
#
#   Then run the pipeline pointing --conda_gatk at the built env PREFIX (printed at the
#   end), keeping conda for everything else:
#     nextflow run main.nf -profile conda,local \
#       --conda_gatk /path/to/envs/pf_cnv_gatk_gcnv  ...other args...
#
# NOTES
#   * The gCNV steps already set THEANO_FLAGS="base_compiledir=tmp" so Theano compiles
#     into the task's work dir, not ~/.theano -- this avoids the NFS lock races that
#     bite a shared home directory. Nothing to configure here.
#   * This is the container-free fallback. The reproducible path remains the
#     broadinstitute/gatk container (see docs/RUNNING_ON_SERVER.md §3).
#
set -euo pipefail

ENV_NAME="${1:-pf_cnv_gatk_gcnv}"
GATK_VER="${2:-4.5.0.0}"

CONDA=mamba
command -v mamba >/dev/null 2>&1 || CONDA=conda
echo ">> using '${CONDA}' to build env '${ENV_NAME}' for GATK ${GATK_VER}"

# --- 1. gatk4 CLI (this also drops gatkPythonPackageArchive.zip + gatkcondaenv.yml on disk) ---
echo ">> [1/4] creating '${ENV_NAME}' with the gatk4 CLI + samtools"
"${CONDA}" create -y -n "${ENV_NAME}" -c conda-forge -c bioconda \
    "gatk4=${GATK_VER}" "samtools>=1.13"

PREFIX="$("${CONDA}" run -n "${ENV_NAME}" bash -c 'echo "$CONDA_PREFIX"')"
SHARE="$(ls -d "${PREFIX}"/share/gatk4-* 2>/dev/null | head -n1 || true)"
[ -n "${SHARE}" ] || { echo "!! could not locate gatk4 share dir under ${PREFIX}/share" >&2; exit 1; }
echo "   env prefix : ${PREFIX}"
echo "   gatk share : ${SHARE}"

# --- 2. add the gCNV Python stack from GATK's own spec (pins guaranteed correct) ---
echo ">> [2/4] layering the gCNV Python stack (gcnvkernel + Theano/PyMC) via gatkcondaenv.yml"
if [ -f "${SHARE}/gatkcondaenv.yml" ]; then
    # run from SHARE so the yml's relative 'gatkPythonPackageArchive.zip' pip entry resolves
    ( cd "${SHARE}" && "${CONDA}" env update -n "${ENV_NAME}" -f gatkcondaenv.yml )
else
    # bundled spec missing -> fetch the release zip (it carries the yml + archive)
    echo "   no bundled gatkcondaenv.yml; downloading the GATK ${GATK_VER} release (~300 MB) ..."
    TMP="$(mktemp -d)"
    URL="https://github.com/broadinstitute/gatk/releases/download/${GATK_VER}/gatk-${GATK_VER}.zip"
    curl -fL "${URL}" -o "${TMP}/gatk.zip"
    unzip -q "${TMP}/gatk.zip" -d "${TMP}"
    ( cd "${TMP}/gatk-${GATK_VER}" && "${CONDA}" env update -n "${ENV_NAME}" -f gatkcondaenv.yml )
    rm -rf "${TMP}"
fi

# --- 3. verify: gcnvkernel imports and the CLI runs ---
echo ">> [3/4] verifying"
"${CONDA}" run -n "${ENV_NAME}" python -c "import gcnvkernel; print('   gcnvkernel ->', gcnvkernel.__file__)"
"${CONDA}" run -n "${ENV_NAME}" gatk --version 2>&1 | sed 's/^/   /'

# --- 4. how to use it ---
echo ">> [4/4] done. Run the pipeline with:"
echo
echo "   nextflow run main.nf -profile conda,local \\"
echo "     --conda_gatk '${PREFIX}' \\"
echo "     ...your other args..."
echo
echo "   (everything except the GATK steps still builds from the in-repo env YAMLs.)"
