#!/bin/bash
#SBATCH --job-name=bd_spectral
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-37%5
#SBATCH --mem=2500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/evidence.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u

