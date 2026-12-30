#!/bin/bash
#SBATCH --job-name=bd_fringepair
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gravity/paired_dates.py "$SLURM_ARRAY_TASK_ID"
date -u
