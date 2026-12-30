#!/bin/bash
#SBATCH --job-name=bd_cuts
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
a=($1)
i=$SLURM_ARRAY_TASK_ID
python -u spectral/forecast_cut.py "${a[i%2]}" $((i/2)) 65536
date -u
