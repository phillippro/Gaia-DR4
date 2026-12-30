#!/bin/bash
#SBATCH --job-name=bd_glextra
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=4300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more GJ_PHASES=all GJ_CLOCK=bary
if [[ $1 == lines ]];then
    python -u gl229/late_spectra.py "$SLURM_ARRAY_TASK_ID"
else
    python -u gl229/extra_velocity.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" "$3" "$4"
fi
date -u
