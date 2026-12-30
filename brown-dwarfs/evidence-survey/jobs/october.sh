#!/bin/bash
#SBATCH --job-name=bd_oct
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-7%4
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=more python -u scripts/gl229_forecast.py "$1" "$SLURM_ARRAY_TASK_ID"
date -u
