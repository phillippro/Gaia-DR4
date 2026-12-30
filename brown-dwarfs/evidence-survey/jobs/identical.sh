#!/bin/bash
#SBATCH --job-name=bd_tied
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    python -u paired/identical.py check
elif [[ "$1" == bridge ]];then
    python -u paired/identical.py bridge "$2" "$SLURM_ARRAY_TASK_ID" 0 16384
else
    python -u paired/identical.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" 0
fi
date -u
