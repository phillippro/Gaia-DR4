#!/bin/bash
#SBATCH --job-name=bd_fcscore
#SBATCH --partition=cpu
#SBATCH --time=00:55:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
a=($1)
if [[ ${2:-forecast} == windows ]];then
    python -u spectral/window_test.py "${a[SLURM_ARRAY_TASK_ID]}"
elif [[ ${2:-forecast} == alias ]];then
    python -u spectral/alias_power.py "${a[SLURM_ARRAY_TASK_ID]}"
else
    python -u spectral/predictive_checks.py "${a[SLURM_ARRAY_TASK_ID]}"
fi
date -u
