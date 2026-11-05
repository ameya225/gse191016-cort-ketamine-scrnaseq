#!/usr/bin/env bash
# Build the analysis environment.
#  1. conda env from env/environment.yml (exact versions, conda-forge + bioconda)
#  2. three Bioconductor annotation DATA packages into env/Rlib. Their conda
#     post-link scripts download from bioconductor.org and can fail silently,
#     so they are installed from the Bioconductor 3.20 source tarballs instead.
set -euo pipefail
cd "$(dirname "$0")/.."
conda env create -f env/environment.yml -n freitas-r || echo "env exists - skipping create"
eval "$(conda shell.bash hook)"; conda activate freitas-r
mkdir -p env/Rlib
BIOC=https://bioconductor.org/packages/3.20/data/annotation/src/contrib
for p in GenomeInfoDbData_1.2.13 GO.db_3.20.0 org.Mm.eg.db_3.20.0; do
  [ -f env/$p.tar.gz ] || curl -sSfL -o env/$p.tar.gz $BIOC/$p.tar.gz
  R CMD INSTALL -l env/Rlib env/$p.tar.gz
done
md5sum env/*.tar.gz 2>/dev/null || md5 env/*.tar.gz
