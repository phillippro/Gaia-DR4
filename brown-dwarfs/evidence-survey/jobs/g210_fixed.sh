#!/bin/bash
#SBATCH --job-name=bd_fixed
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2950M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    python -u paired/check_extended.py g210_augmented.csv 4 "$2"
    python -u paired/g210_fixed.py check "$2"
else
    python -u paired/g210_fixed.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
