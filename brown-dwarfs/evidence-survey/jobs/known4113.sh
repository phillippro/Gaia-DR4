#!/bin/bash
#SBATCH --job-name=bd_4113
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-8%5
#SBATCH --mem=2250M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=more python -u scripts/known4113.py "$@" "$SLURM_ARRAY_TASK_ID"
date -u
