#!/bin/bash
#SBATCH --job-name=bd_lawpost
#SBATCH --partition=cpu
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
list=($1)
python -u spectral/noise_post.py "${list[SLURM_ARRAY_TASK_ID]}" "$2"
date -u
