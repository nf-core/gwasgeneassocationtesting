#!/usr/bin/env bash
# Legacy manual setup. The pipeline now builds PascalX as a Nextflow process;
# see modules/local/pascalx_compile/README.md. This script does not install CuPy.
# =============================================================================
# Reproduce the prebuilt PascalX conda environment used by the PASCALX and
# PASCALX_REFPANEL_CONVERTER processes.
#
# Why a prebuilt env instead of a module environment.yml:
#   PascalX is not published on PyPI/conda in an installable form. It ships a C++
#   core that must be compiled with `make`, then installed with setup.py. So the
#   pipeline points those two processes at this prebuilt env via
#   custom_nextflow.config (`process.withName: 'PASCALX|PASCALX_REFPANEL_CONVERTER'`).
#
# Run once on the cluster. Adjust ENV_NAME / CLONE_DIR as needed and update the
# conda path in custom_nextflow.config to match.
# =============================================================================
set -euo pipefail

ENV_NAME=pascalx
CLONE_DIR="$HOME/code/PascalX"
PASCALX_REPO=https://github.com/BergmannLab/PascalX.git   # v0.0.5 (commit 79ecec6)

# 1. Clone + compile the C++ core ------------------------------------------------
if [ ! -d "$CLONE_DIR" ]; then
    git clone "$PASCALX_REPO" "$CLONE_DIR"
fi
cd "$CLONE_DIR"
make all            # builds build/lib/lib{ruben,davies,wchissum}.so  (needs g++, make, libquadmath)

# 2. Create the conda env with all PascalX + pipeline deps -----------------------
#    (numpy/scipy/pandas for our wrapper scripts; plink for PASCALX_REFPANEL_CONVERTER)
mamba create -y -n "$ENV_NAME" -c conda-forge -c bioconda \
    python=3.12 plink cffi numpy scipy pandas \
    matplotlib-base seaborn sortedcontainers tqdm progressbar2 fastnumbers cxx-compiler

# 3. Install the PascalX python package (compiles the cffi extensions) ------------
#    Must run from python/ so the relative ../build/lib path resolves.
cd "$CLONE_DIR/python"
"$(conda info --base)/envs/$ENV_NAME/bin/python" setup.py install

# 4. Make the C++ libs findable at runtime ---------------------------------------
#    PascalX_core.so has RPATH = <env>/lib, so drop the libs there.
ENV_PREFIX="$(conda info --base)/envs/$ENV_NAME"
cp "$CLONE_DIR"/build/lib/lib{ruben,davies,wchissum}.so "$ENV_PREFIX/lib/"

# 5. Patch: accept CHR:POS:REF:ALT SNP ids -------------------------------------
#    Upstream PascalX only keeps SNPs whose id starts with 'rs'. This pipeline
#    uses CHR:POS:REF:ALT ids everywhere (bim / normalized GWAS / .annot), so
#    without this patch PascalX imports 0 SNPs and scores nothing.
#    Patched in the clone (R/refpanel.py:140, genescorer.py:228); re-copy here
#    in case the env holds a separate copy from setup.py install.
SITE="$ENV_PREFIX/lib/python3.12/site-packages/PascalX"
sed -i "s/if L\[1\]\[0:2\] == 'rs':/if len(L[1]) > 0:/" "$SITE/refpanel.py" "$CLONE_DIR/python/PascalX/refpanel.py" || true
sed -i "s/and L\[rscol\]\[:2\]=='rs':/and len(L[rscol]) > 0:/"  "$SITE/genescorer.py" "$CLONE_DIR/python/PascalX/genescorer.py" || true

# 6. Smoke test ------------------------------------------------------------------
"$ENV_PREFIX/bin/python" -c "from PascalX import genescorer, refpanel, genome; genescorer.chi2sum(); print('PascalX OK')"
echo "Done. Set the conda path in custom_nextflow.config to: $ENV_PREFIX"
