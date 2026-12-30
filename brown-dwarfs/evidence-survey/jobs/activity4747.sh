#!/bin/bash
#SBATCH --job-name=bd_act
#SBATCH --partition=cpu
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-23%6
#SBATCH --mem=1600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=flex
python -u scripts/activity4747.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
