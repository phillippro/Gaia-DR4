#!/bin/bash
set -eu
mkdir -p runs
for seed in 412 523 634; do
 for case in directzero directlow;do echo "$case $seed";done
done | xargs -P "${JOBS:-3}" -n2 bash -c 'python -u smc.py 17 L dark "$2" 3072 14 "$1" >"runs/smc_17_L_dark_${2}_${1}.log" 2>&1' _
