#!/bin/bash
# Run a command inside the ejmhg-ldl Conda environment with one thread.
set -euo pipefail

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 R_DATATABLE_NUM_THREADS=1

conda run --no-capture-output --name ejmhg-ldl /bin/bash -c '
  export PATH="$CONDA_PREFIX/bin:$PATH"
  exec "$@"
' ejmhg-ldl "$@"
