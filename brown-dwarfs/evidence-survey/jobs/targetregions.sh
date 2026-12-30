#!/bin/bash
#SBATCH --job-name=bd_limits
#SBATCH --partition=cpu
#SBATCH --time=03:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2850M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u paired/target_regions.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
