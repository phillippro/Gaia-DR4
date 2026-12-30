#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=01:55:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
for ((r=0; r<$2; r++));do
    python -u spectral/assigned_summary.py "$((SLURM_ARRAY_TASK_ID+7*r))" "$1"
done
if [[ "$SLURM_ARRAY_TASK_ID" == 0 ]];then
    python -u spectral/assigned_summary.py pool "$@"
fi
date -u
