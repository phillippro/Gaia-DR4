#!/bin/bash
#SBATCH --job-name=bd_channel
#SBATCH --partition=cpu
#SBATCH --time=04:15:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2350M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=flex
i=$SLURM_ARRAY_TASK_ID
case "$1" in
 test) python -u scripts/apportion.py test ;;
 fit) for r in "${@:2}";do
     python -u scripts/apportion.py fit "$i" "$r"
   done ;;
 analyze) python -u scripts/apportion.py analyze "$i" "$2" ;;
esac
date -u
