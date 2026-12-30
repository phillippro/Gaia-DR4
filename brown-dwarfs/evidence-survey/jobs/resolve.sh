#!/bin/bash
#SBATCH --job-name=bd_resolve
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-21%5
#SBATCH --mem=2700M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more
kind="$1"
shift
python -u gl229/importance.py "$kind" "$SLURM_ARRAY_TASK_ID" "$@"
date -u
