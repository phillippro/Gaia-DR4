#!/bin/bash
#SBATCH --job-name=bd_tiles
#SBATCH --partition=cpu
#SBATCH --time=01:20:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=6100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
cases=(main hot fine sharp dense precise tight)
python -u gravity/field_tiles.py "$1" "$2" "${cases[$SLURM_ARRAY_TASK_ID]}"
