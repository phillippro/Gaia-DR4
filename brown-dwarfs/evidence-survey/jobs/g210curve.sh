#!/bin/bash
#SBATCH --job-name=bd_g210curve
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2850M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u paired/g210_curve.py "${SLURM_ARRAY_TASK_ID:--1}" "$@"
date -u
