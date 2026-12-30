#!/bin/bash
#SBATCH --job-name=bd_cdpair
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-25%5
#SBATCH --mem=2500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/projection.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u

