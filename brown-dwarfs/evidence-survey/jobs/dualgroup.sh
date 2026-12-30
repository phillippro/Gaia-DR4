#!/bin/bash
#SBATCH --job-name=bd_dualgroup
#SBATCH --partition=cpu
#SBATCH --time=03:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1850M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=${SLURM_ARRAY_TASK_ID:-0}
entry=paired/search.py
if [[ $1 == *.py ]];then entry="$1";shift;fi
for model in 0 1 2 3;do
    python -u "$entry" "$1" $((4*i+model)) "$2" "$3"
done
python -u "$entry" bridge "$1" "$i" "$3" "$4"
date -u

