#!/bin/bash
#SBATCH --job-name=bd_perturb
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1700M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    python -u spectral/mutual_local.py check
elif [[ $1 == nearby ]];then
    python -u spectral/mutual_nearby.py "$SLURM_ARRAY_TASK_ID" "$2" "$3" "$4"
elif [[ $1 == span ]];then
    python -u spectral/mutual_long.py "$SLURM_ARRAY_TASK_ID" "$2"
else
    python -u spectral/mutual_local.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
