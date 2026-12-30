#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=00:55:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/common_pixels.py "$SLURM_ARRAY_TASK_ID"
date -u
