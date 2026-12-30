#!/bin/bash
#SBATCH --job-name=bd_nonlinear
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=4400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    python -u spectral/nonlinear.py check
else
    python -u spectral/nonlinear.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
