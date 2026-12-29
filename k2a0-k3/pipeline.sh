#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1
for P in 0 12.0568 41.226; do
 for i in 1 2 3; do
  n=2048
  if [ "$i" = 3 ]; then n=4096; fi
  python bayes.py "$P" "$n" "$i"
 done
done
python apogee.py
for k in 0 12 41; do
 python rejuvenate.py "$k"
 cp "update${k}_119.npz" "physical${k}.npz"
done
python jointstats.py
python jdynamics.py
