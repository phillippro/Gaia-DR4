#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work="${1:-input}"
out="${2:-rerun}"
mkdir -p "$out"
python reduce.py "$work"
python sample.py "$work"
python measure.py "$work" "$out"
python long_lags.py "$work" "$out"
python check.py "$work" "$out"
python expanded.py "$work" "$out"
python figures.py "$out"
