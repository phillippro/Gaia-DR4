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
j=$SLURM_ARRAY_TASK_ID
folder=runs/$1
mkdir -p "$folder"
echo "$(date -Is) job=$SLURM_JOB_ID branch=$j args=$*"
exec ./work/direct "$j" "$folder" "$2" "$3" "$4" "$5" "$6" "$7"
