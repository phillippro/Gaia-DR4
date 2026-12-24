#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
case_name=${1:-shared}
n=${2:-12}
pids=""
for chain in 0 1 2 3; do
    python3 sample.py "$chain" --case "$case_name" --chunks "$n" > "../work/posterior/${case_name}_${chain}.log" 2>&1 &
    pids="$pids $!"
done
failed=0
for pid in $pids; do wait "$pid" || failed=1; done
exit "$failed"
