#!/bin/bash
#SBATCH --job-name=bd_altbar
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-16%5
#SBATCH --mem=2500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if (( SLURM_ARRAY_TASK_ID < 9 )); then export BD_LINKS=flex; else export BD_LINKS=hill; fi
python -u scripts/robust_ratios.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u

