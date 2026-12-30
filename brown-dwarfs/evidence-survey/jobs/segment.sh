#!/bin/bash
#SBATCH --job-name=bd_segment
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-19%6
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/segments_direct.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u

