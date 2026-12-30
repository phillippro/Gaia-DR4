#!/bin/bash
#SBATCH --job-name=bd_glstable
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-17%6
#SBATCH --mem=2100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=more python -u scripts/gl229_dynamics.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
