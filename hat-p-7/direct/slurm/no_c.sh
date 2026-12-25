#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%A_%a.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/no_c.sha256
mkdir -p omitted
j=$SLURM_ARRAY_TASK_ID
path=$(printf 'omitted/%03d.tsv' "$j")
test ! -e "$path"
./work/no_c "$j" 2000000 > "$path.partial"
mv "$path.partial" "$path"
