#!/bin/bash
#SBATCH --job-name=bd_k1cv
#SBATCH --partition=cpu
#SBATCH --time=01:25:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export K1_MORE=1
if [[ $1 == check ]];then
    python -u wide/k1_predict.py check
else
    python -u wide/k1_predict.py "$SLURM_ARRAY_TASK_ID" "$1"
fi
date -u
