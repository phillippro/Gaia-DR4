#!/bin/bash
#SBATCH --job-name=bd_changes
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/future_contrasts.py "$SLURM_ARRAY_TASK_ID"
date -u
