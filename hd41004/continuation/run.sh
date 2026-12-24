#!/bin/sh
# Run from this directory. Optional HD41004_DATA points at the snapshot root.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLBACKEND=Agg
out="${1:-work/reproduction}"
export HD41004_OUT="$out"
python="${PYTHON:-python3}"
if [ -n "${HD41004_DATA:-}" ]; then
    set -- --data "$HD41004_DATA"
else
    set --
fi
"$python" binary.py --out "$out" "$@"
"$python" forecast.py --out "$out" "$@"
"$python" figure.py --out "$out" "$@"
"$python" -m unittest -v test_continuation
