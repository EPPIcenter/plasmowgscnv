#!/usr/bin/env bash
#
# Build a conda/mamba env that can run GATK gCNV without a container.
#
# envs/gatk.yml installs only the gatk4 CLI. The gCNV steps (DetermineGermlineContigPloidy,
# GermlineCNVCaller) also import the `gcnvkernel` Python package, which is not on conda or PyPI: it
# ships inside GATK as `gatkPythonPackageArchive.zip` and needs a pinned Python/Theano/PyMC stack.
# Without it they fail with:
#     ModuleNotFoundError: No module named 'gcnvkernel'
# This script adds that stack to a gatk4 env from GATK's own conda spec (`gatkcondaenv.yml`), so the
# pins always match the GATK version.
#
# USAGE
#   bash envs/build_gatk_gcnv_conda_env.sh [ENV_NAME] [GATK_VERSION]
#     ENV_NAME      conda env name to create   (default: pf_cnv_gatk_gcnv)
#     GATK_VERSION  must match envs/gatk.yml    (default: 4.5.0.0)
#
#   Then pass the built env's prefix (printed at the end) as --conda_gatk:
#     nextflow run main.nf -profile conda,local \
#       --conda_gatk /path/to/envs/pf_cnv_gatk_gcnv  ...other args...
#
# NOTES
#   * The gCNV steps set THEANO_FLAGS="base_compiledir=tmp", so Theano compiles into the task's work
#     dir rather than ~/.theano, which avoids lock races on a shared home directory.
#   * Containers remain the recommended route; see docs/RUNNING_ON_SERVER.md, section 3.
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

# --- 2. add the gCNV Python stack from GATK's own spec ---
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
