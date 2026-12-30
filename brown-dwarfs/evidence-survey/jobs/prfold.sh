#!/bin/bash
#SBATCH --job-name=bd_shcv
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
for ((rep=$4; rep<$4+$5; rep++));do
    python -u spectral/profile_orbit.py "$SLURM_ARRAY_TASK_ID" "$1" "$2" "$3" "$rep" "$6"
done
date -u
