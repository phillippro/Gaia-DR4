#!/bin/bash
#SBATCH --job-name=bd_glspl
#SBATCH --partition=cpu
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more GJ_PHASES=all GJ_CLOCK=bary
python -u gl229/splits.py "$1" "$SLURM_ARRAY_TASK_ID" "${2:-600}" "${3:-0}"
date -u
