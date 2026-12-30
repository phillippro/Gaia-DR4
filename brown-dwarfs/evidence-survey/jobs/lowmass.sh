#!/bin/bash
#SBATCH --job-name=bd_tail
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more
python -u scripts/gl_tilt.py "$SLURM_ARRAY_TASK_ID" "$1"
date -u
