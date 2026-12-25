#!/bin/bash
#SBATCH -p cpu
#SBATCH -n 1
#SBATCH -N 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%A_%a.log
#SBATCH --signal=USR1@120
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/rep.sha256
mkdir -p runs/rep
exec ./work/rep "$SLURM_ARRAY_TASK_ID" runs/rep "$1" "$2" "$3" 1e-8 10000 0
