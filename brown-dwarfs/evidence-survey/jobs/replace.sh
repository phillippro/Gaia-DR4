#!/bin/bash
#SBATCH --job-name=bd_replace
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-13%4
#SBATCH --mem=2850M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
 python -u scripts/replaced.py check
 BD_LINKS=flex python -u scripts/replaced.py check
else
 i=$SLURM_ARRAY_TASK_ID
 if ((i>=7));then export BD_LINKS=flex;fi
 n=$((i%7))
 for r in 0 1 2;do
  python -u scripts/replaced.py "$((n+7*r))"
 done
 python -u scripts/replaced.py summary "$n"
fi
date -u
