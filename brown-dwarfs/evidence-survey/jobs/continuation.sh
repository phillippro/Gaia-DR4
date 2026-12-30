#!/bin/bash
#SBATCH --job-name=bd_cont
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
a=($1)
i=$SLURM_ARRAY_TASK_ID
python -u spectral/prospective.py "${a[i%2]}" $((i/2)) "$2" "$3"
date -u
