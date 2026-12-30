#!/bin/bash
#SBATCH --job-name=bd_timecheck
#SBATCH --partition=cpu
#SBATCH --time=00:25:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1700M
#SBATCH --array=0-7%2
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gl229/chronology.py "$SLURM_ARRAY_TASK_ID"
date -u
