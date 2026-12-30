#!/bin/bash
#SBATCH --job-name=bd_width
#SBATCH --partition=cpu
#SBATCH --time=02:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2540M
#SBATCH --array=0-175%8
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u scripts/stellar.py fit "$SLURM_ARRAY_TASK_ID"
date -u
