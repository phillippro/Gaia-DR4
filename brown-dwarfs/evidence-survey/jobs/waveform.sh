#!/bin/bash
#SBATCH --job-name=bd_wave
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2700M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/identifiable.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
