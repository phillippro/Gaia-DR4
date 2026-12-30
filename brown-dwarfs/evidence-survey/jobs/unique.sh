#!/bin/bash
#SBATCH --job-name=bd_unique
#SBATCH --partition=cpu
#SBATCH --time=01:25:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $2 == windows ]];then
    python -u spectral/alias_bank.py "$1" "$SLURM_ARRAY_TASK_ID"
elif [[ $2 == forecast ]];then
    python -u spectral/union_future.py "$1" "$SLURM_ARRAY_TASK_ID"
else
    python -u spectral/unique.py "$1" "$SLURM_ARRAY_TASK_ID" "$2"
fi
