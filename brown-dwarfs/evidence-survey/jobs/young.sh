#!/bin/bash
#SBATCH --job-name=bd_young
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-24%6
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == test ]];then
  bash young/build.sh
  python -u young/validate.py
else
  python -u young/scan.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
