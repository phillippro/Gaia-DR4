#!/bin/bash
#SBATCH --job-name=bd_cdscale
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1
python -u spectral/continuous.py "$1" "$2" "$SLURM_ARRAY_TASK_ID" "$3"
date -u
