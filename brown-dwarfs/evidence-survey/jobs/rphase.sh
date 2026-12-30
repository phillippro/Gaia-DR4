#!/bin/bash
#SBATCH --job-name=bd_rphase
#SBATCH --partition=cpu
#SBATCH --time=04:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u spectral/reserve_orbit.py "$SLURM_ARRAY_TASK_ID" "$1"
date -u
