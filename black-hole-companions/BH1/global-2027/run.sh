#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for job in prepare calendar27 bank expand evidence design27 forecast inspect_rates dense_run templates matched report; do
  python "$job.py"
done
