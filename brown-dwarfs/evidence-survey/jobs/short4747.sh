#!/bin/bash
#SBATCH --job-name=bd_stellar
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-63%10
#SBATCH --mem=1800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
slot=$((SLURM_ARRAY_TASK_ID % 32))
if (( slot < 10 || (slot >= 20 && slot < 28) )); then export BD_LINKS=flex; else export BD_LINKS=hill;fi
python -u scripts/short4747.py "$SLURM_ARRAY_TASK_ID"
date -u
