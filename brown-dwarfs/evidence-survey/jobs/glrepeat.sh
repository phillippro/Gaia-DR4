#!/bin/bash
#SBATCH --job-name=bd_repeat
#SBATCH --partition=cpu
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-15%5
#SBATCH --mem=1900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gl229/repeat.py "$SLURM_ARRAY_TASK_ID"
date -u
