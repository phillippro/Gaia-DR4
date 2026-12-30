#!/bin/bash
#SBATCH --job-name=bd_profiles
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/profile_cross.py "$SLURM_ARRAY_TASK_ID"
date -u

