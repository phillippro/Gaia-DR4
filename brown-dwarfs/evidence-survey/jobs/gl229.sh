#!/bin/bash
#SBATCH --job-name=bd_double
#SBATCH --partition=cpu
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-14%5
#SBATCH --mem=1800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=more python -u scripts/gl229_rv.py "$@" "$SLURM_ARRAY_TASK_ID"
date -u
