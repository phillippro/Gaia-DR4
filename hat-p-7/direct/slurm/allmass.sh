#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%A_%a.log
#SBATCH --signal=USR1@120
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/compact.sha256
sha256sum --quiet -c work/allmass.sha256
mkdir -p continuations
name=$(printf "%s_%03d_%s" "$1" "$SLURM_ARRAY_TASK_ID" "$2")
exec ./work/allmass/compact "export/anchors/$name.txt" "continuations/${name}_$3" "$4" "$3" "$5"
