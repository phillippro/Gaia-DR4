#!/bin/bash
#SBATCH --job-name=bd_verify
#SBATCH --partition=cpu
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
set -eu
for (( index=0; index<15; index++ )); do
    python -u spectral/split_check.py "$((15 * SLURM_ARRAY_TASK_ID + index))" apply "$1"
done
python -u spectral/split_check.py "$SLURM_ARRAY_TASK_ID" reduce "$1"
date -u

