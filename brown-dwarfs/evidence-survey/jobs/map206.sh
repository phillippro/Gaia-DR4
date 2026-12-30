#!/bin/bash
#SBATCH --job-name=bd_map206
#SBATCH --partition=cpu
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gravity/map206.py "$SLURM_ARRAY_TASK_ID" "$@"
date -u
