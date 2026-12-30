#!/bin/bash
#SBATCH --job-name=bd_shared
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-35%4
#SBATCH --mem=2900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more
python -u gl229/common_error.py "$SLURM_ARRAY_TASK_ID"
date -u
