#!/bin/bash
#SBATCH --job-name=bd_extpower
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=4000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/extended_recovery.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
