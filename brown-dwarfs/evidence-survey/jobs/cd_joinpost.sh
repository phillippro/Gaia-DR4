#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=01:50:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
a=(rawseg90 rawsegBT rawsegSpline)
python -u spectral/union_post.py "${a[SLURM_ARRAY_TASK_ID]}"
