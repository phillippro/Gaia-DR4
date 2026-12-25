#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%j.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
if [ ! -x work/anchor ] || [ anchor.c -nt work/anchor ]; then CC=gcc bash build.sh anchor; fi
label=$1
shift
mkdir -p export/anchors
while [ "$#" -gt 0 ]; do
    group=$1
    j=$2
    shift 2
    dest=$(printf 'export/anchors/%s_%03d_%s.txt' "$group" "$j" "$label")
    if [ "$group" = rep ]; then
        sha256sum --quiet -c work/rep.sha256
        ./work/rep_anchor "$j" "runs/$group" "$dest"
    else
        ./work/anchor "$j" "runs/$group" "$dest"
    fi
done
