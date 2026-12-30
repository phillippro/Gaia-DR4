#!/bin/bash
#SBATCH --job-name=bd_mapB
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=fringe
python -u gravity/withheld_b.py "$1" "$2" "$SLURM_ARRAY_TASK_ID"
