#!/bin/bash
#SBATCH --job-name=bd_newstar
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == check ]];then
    python -u paired/accelerate_b.py check
elif [[ $1 == verifyAFOE ]];then
    python -u paired/planetary.py check
    python -u paired/accelerate_b.py check
elif [[ $1 == bridge ]];then
    python -u paired/accelerate_b.py bridge "$2" "$SLURM_ARRAY_TASK_ID" "${3:-0}" "${4:-16384}"
else
    python -u paired/accelerate_b.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" "${3:-0}"
fi
date -u
