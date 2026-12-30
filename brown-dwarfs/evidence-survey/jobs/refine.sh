#!/bin/bash
#SBATCH --job-name=bd_ytest
#SBATCH --partition=cpu
#SBATCH --time=01:25:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3250M
#SBATCH --array=0-42%4
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == test ]];then python -u young/refine.py test
else python -u young/refine.py "$SLURM_ARRAY_TASK_ID" "$1";fi
date -u
