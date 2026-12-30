#!/bin/bash
#SBATCH --job-name=bd_design
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-5%4
#SBATCH --mem=3200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/visits_test.py "$SLURM_ARRAY_TASK_ID"
date -u

