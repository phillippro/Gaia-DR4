#!/bin/bash
#SBATCH --job-name=bd_balcolour
#SBATCH --partition=cpu
#SBATCH --time=05:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export GJ_PHASES=all GJ_CLOCK=bary BD_LINKS=more
python -u gl229/balanced_colour.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" "$3" "$4" "$5" "${6:-run}"
date -u
