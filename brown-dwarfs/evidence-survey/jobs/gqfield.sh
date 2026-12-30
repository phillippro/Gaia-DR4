#!/bin/bash
#SBATCH --job-name=bd_gqfield
#SBATCH --partition=cpu
#SBATCH --time=01:40:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == check ]];then
  python -u young/gq_field.py check
else
  python -u young/gq_field.py "$1" "$SLURM_ARRAY_TASK_ID" "$2"
fi
date -u
