#!/bin/bash
#SBATCH --job-name=bd_glsky
#SBATCH --partition=cpu
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-5%5
#SBATCH --mem=1800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gl229/calibrate.py "$SLURM_ARRAY_TASK_ID"
date -u
