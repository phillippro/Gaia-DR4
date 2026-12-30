#!/bin/bash
#SBATCH --job-name=bd_omit
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-27%7
#SBATCH --mem=2200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/omissions.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u

