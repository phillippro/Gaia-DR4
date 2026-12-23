#!/bin/bash
set -eu
mkdir -p runs
for seed in 412 523 634; do
  for row in 'H direct30' 'L directrvs' 'H directrvs';do
    echo "$row $seed"
  done
done | xargs -P "${JOBS:-4}" -n3 bash -c 'python -u smc.py 12 "$1" dark "$3" 4096 16 "$2" >"runs/smc_12_${1}_dark_${3}_${2}.log" 2>&1' _
