#!/bin/bash
#SBATCH --job-name=bd_mscores
#SBATCH --partition=cpu
#SBATCH --time=00:25:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export GJ_PHASES=all GJ_CLOCK=bary BD_LINKS=more
python -u gl229/motion_pilot.py "$SLURM_ARRAY_TASK_ID" "$1"
date -u
