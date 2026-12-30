#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=01:20:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
IFS=, read -r -a s <<< "$1"
k=$SLURM_ARRAY_TASK_ID
python -u spectral/kpic.py "${s[$((k % ${#s[@]}))]}" "$((k / ${#s[@]}))" "${2:-0}"
date -u
