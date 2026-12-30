#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == check ]];then
 g++ -O3 -std=c++17 -ffp-contract=off -fno-math-errno -shared -fPIC paired/drift.cpp -o lib/drift.part.so
 mv lib/drift.part.so lib/drift.so
 python -u paired/drift.py check
elif [[ $1 == bridge ]];then
 python -u paired/drift.py bridge "$2" "$SLURM_ARRAY_TASK_ID" 0 16384
else
 python -u paired/drift.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" 0
fi
date -u
