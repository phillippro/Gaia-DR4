#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
for name in flare planets disk audit robust validate check figs blind; do
  echo "$name"
  python "$name.py" > "$name.log"
done
