#!/bin/bash
#SBATCH --job-name=bd_cprior
#SBATCH --partition=cpu
#SBATCH --time=00:50:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=fringe
python -u scripts/predict_c.py "$SLURM_ARRAY_TASK_ID" "$1" "${2:-0}"
date -u
