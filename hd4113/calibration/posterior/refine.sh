#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
case_name=${1:-shared}
python3 refine.py "$case_name" train
pids=""
for chain in 0 1 2 3; do
    python3 refine.py "$case_name" "$chain" > "../work/posterior/refine_${case_name}_${chain}.log" 2>&1 &
    pids="$pids $!"
done
failed=0
for pid in $pids; do wait "$pid" || failed=1; done
exit "$failed"
