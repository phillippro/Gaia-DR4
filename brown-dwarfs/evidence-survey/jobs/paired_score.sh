#!/bin/bash
#SBATCH --job-name=bd_pairtest
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-9%5
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=flex python -u scripts/paired_score.py "$SLURM_ARRAY_TASK_ID"
date -u
