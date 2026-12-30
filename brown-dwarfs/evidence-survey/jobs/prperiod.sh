#!/bin/bash
#SBATCH --job-name=bd_pfreq
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/profile_period.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
