#!/bin/bash
#SBATCH --job-name=bd_shnew
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
IFS=, read -r -a opts <<< "$1"
ix=$SLURM_ARRAY_TASK_ID
python -u spectral/profile_forecast.py "${opts[$((ix % ${#opts[@]}))]}" "$((ix / ${#opts[@]}))" "$2"
date -u
