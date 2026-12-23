#!/bin/bash
set -eu
mkdir -p runs
for seed in 809 927 1026; do
 for row in H L; do echo "$row $seed"; done
done | xargs -P "${JOBS:-4}" -n2 bash -c 'python -u smc.py 12 "$1" dark "$2" 6144 28 directdeep >"runs/smc_12_${1}_dark_${2}_directdeep.log" 2>&1' _
