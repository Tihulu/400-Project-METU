#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for d in tests cube_reference strip vqe split one_loop two_loop chain; do
    python -m unittest discover -s "$d" -v
done
