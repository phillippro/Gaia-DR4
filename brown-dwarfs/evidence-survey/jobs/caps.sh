#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/common_poles.py "$1" "$SLURM_ARRAY_TASK_ID" "${@:2}"
date -u
