#!/bin/bash
#SBATCH --job-name=bd_shortarc
#SBATCH --partition=cpu
#SBATCH --time=02:10:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-44%6
#SBATCH --mem=2200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=more python -u scripts/shortarcs.py "$@" "$SLURM_ARRAY_TASK_ID"
date -u
