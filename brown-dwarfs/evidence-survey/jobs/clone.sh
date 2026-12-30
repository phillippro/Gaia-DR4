#!/bin/bash
#SBATCH --job-name=bd_cloned
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u paired/same_amplitude.py "$1" "${SLURM_ARRAY_TASK_ID:-all}" "${2:-8192}" "${3:-8}"
date -u
