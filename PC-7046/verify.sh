#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
if command -v python3 >/dev/null 2>&1; then
    exec python3 -I -B verify.py
else
    exec python -I -B verify.py
fi
