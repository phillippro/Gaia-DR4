#!/bin/bash
#SBATCH --job-name=bd_direct
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-21%7
#SBATCH --mem=1800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/direct_forecast.py "$SLURM_ARRAY_TASK_ID" 1792
date -u

