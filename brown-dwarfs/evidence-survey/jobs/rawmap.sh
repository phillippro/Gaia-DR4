#!/bin/bash
#SBATCH --job-name=bd_rawmap
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3500M
#SBATCH --array=0-23%6
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$3" == bootstrap ]]; then
    python -u gravity/raw_bootstrap.py "$1" "$2" "$SLURM_ARRAY_TASK_ID" "$4"
elif [[ "$3" == null ]]; then
    python -u gravity/raw_null.py "$1" "$2" "$SLURM_ARRAY_TASK_ID"
else
    python -u gravity/astrometric.py "$1" "$2" "$SLURM_ARRAY_TASK_ID"
fi
date -u
