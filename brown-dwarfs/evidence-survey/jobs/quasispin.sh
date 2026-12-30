#!/bin/bash
#SBATCH --job-name=bd_quasi
#SBATCH --partition=cpu
#SBATCH --time=01:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1830M
#SBATCH --array=0-7%3
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gl229/quasispin.py "$SLURM_ARRAY_TASK_ID"
date -u
