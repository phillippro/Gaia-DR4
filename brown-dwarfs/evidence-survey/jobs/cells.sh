#!/bin/bash
#SBATCH --job-name=bd_mgrid
#SBATCH --partition=cpu
#SBATCH --time=00:32:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --array=0-59%5
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i="$SLURM_ARRAY_TASK_ID"
if ((i>=42));then export BD_LINKS=flex
elif ((i>=30));then export BD_LINKS=more
else export BD_LINKS=normal;fi
if ((i>=54 && i<57));then export BD_LINKS=normal;fi
python -u scripts/conditional_cells.py "$i" "${1:-15}"
date -u
