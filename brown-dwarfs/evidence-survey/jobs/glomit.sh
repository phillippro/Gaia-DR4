#!/bin/bash
#SBATCH --job-name=bd_inomit
#SBATCH --partition=cpu
#SBATCH --time=02:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-7%3
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == test ]];then python -u gl229/omission.py test
else python -u gl229/omission.py "$SLURM_ARRAY_TASK_ID";fi
date -u
