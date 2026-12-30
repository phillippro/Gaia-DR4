#!/bin/bash
#SBATCH --job-name=bd_dual
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1950M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=${SLURM_ARRAY_TASK_ID:-0}
if [[ $1 == build ]];then
  bash paired/build.sh
  python -u paired/check.py all checked.csv 4
elif [[ $1 == bridge ]];then
  python -u paired/search.py bridge "$2" "$i" "$3" "$4"
else
  python -u paired/search.py "$1" "$i" "$2" "$3"
fi
date -u
