#!/bin/bash
#SBATCH --job-name=bd_poles
#SBATCH --partition=cpu
#SBATCH --time=01:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2250M
#SBATCH --array=0-71%7
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
id=$SLURM_ARRAY_TASK_ID
case "$1" in
check) annual=$id;;
fit) g=$(((id%36)/4)); if [[ "$g" == 3 || "$g" == 4 || "$g" == 8 ]];then annual=0;else annual=1;fi;;
summary) annual=$((id<6));;
third) annual=$((id<12));;
esac
if test "$annual" -eq 1;then export BD_LINKS=flex;else export BD_LINKS=1;fi
python -u scripts/poles.py "$1" "$id"
date -u
