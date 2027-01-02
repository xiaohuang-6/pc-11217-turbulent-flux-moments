#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
python3 -B verify.py
python3 -B tamper_test.py
