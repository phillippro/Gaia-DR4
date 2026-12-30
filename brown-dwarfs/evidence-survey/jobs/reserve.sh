#!/bin/bash
#SBATCH --job-name=bd_reserve
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/profile_reserve.py "$SLURM_ARRAY_TASK_ID"
date -u
