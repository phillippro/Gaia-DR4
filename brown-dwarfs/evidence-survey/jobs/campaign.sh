#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=01:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3550M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/campaign.py "$1" "$SLURM_ARRAY_TASK_ID" "$2"
date -u
