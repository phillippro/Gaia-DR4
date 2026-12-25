#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%j.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0 python/3.11.7-gcc-12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/compact.sha256
if [ ! -x work/allmass/anchor ]; then CC=gcc python3 build_allmass.py --anchor-only; fi
group=$1
shift
mkdir -p export/anchors
for j in "$@"; do
    file=$(printf 'export/anchors/%s_%03d_check.txt' "$group" "$j")
    ./work/allmass/anchor "$j" "runs/$group" "$file"
done
