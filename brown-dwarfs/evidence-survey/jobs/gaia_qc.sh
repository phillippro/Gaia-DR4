#!/bin/bash
#SBATCH --job-name=bd_al
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2550M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/gaia_alternative.py "$SLURM_ARRAY_TASK_ID"
date -u
