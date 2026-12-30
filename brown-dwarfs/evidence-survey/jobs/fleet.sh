#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=7400M
#SBATCH --time=05:15:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
IFS=',' read -ra targets <<< "$2"
n=${#targets[@]}
i=$((SLURM_ARRAY_TASK_ID % n))
export SLURM_ARRAY_TASK_ID=$((SLURM_ARRAY_TASK_ID/n))
python -u scripts/assign_temper.py "$1" "${targets[i]}" "${@:3}"
date -u
