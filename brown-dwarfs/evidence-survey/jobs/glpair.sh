#!/bin/bash
#SBATCH --job-name=bd_glB
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-23%6
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u gl229/template.py "$SLURM_ARRAY_TASK_ID"
date -u
