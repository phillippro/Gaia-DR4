#!/bin/bash
#SBATCH --job-name=bd_dynflex
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-11%6
#SBATCH --mem=1500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=flex python -u scripts/hierarchy_direct.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u

