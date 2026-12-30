#!/bin/bash
#SBATCH --job-name=bd_cdfractions
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    python -u spectral/physical_direct.py check
else
    python -u spectral/physical_direct.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
