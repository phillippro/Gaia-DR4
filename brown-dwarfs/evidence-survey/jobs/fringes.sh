#!/bin/bash
#SBATCH --job-name=bd_modes
#SBATCH --partition=cpu
#SBATCH --time=01:15:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3650M
#SBATCH --array=0-5%3
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
opts=(0 1 11 5 6 4)
i=$SLURM_ARRAY_TASK_ID
python -u gravity/modes.py "$1" "$2" "${opts[i]}" "${3:-1024}"
date -u
