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
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared paired/planetary.cpp -o lib/planetary.tmp.so
    mv lib/planetary.tmp.so lib/planetary.so
    python -u paired/planetary.py check
elif [[ $1 == bridge ]];then
    python -u paired/planetary.py bridge "$2" "$SLURM_ARRAY_TASK_ID" "${3:-0}" "${4:-16384}"
else
    python -u paired/planetary.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" "${3:-0}"
fi
date -u
