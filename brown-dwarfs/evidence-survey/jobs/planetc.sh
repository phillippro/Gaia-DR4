#!/bin/bash
#SBATCH --job-name=bd_206c
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-7%2
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=flex
python -u scripts/planet_c.py "$SLURM_ARRAY_TASK_ID"
date -u
