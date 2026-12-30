#!/bin/bash
#SBATCH --job-name=bd_knownbc
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared paired/coexisting.cpp -o lib/coexisting.so
    python -u paired/coexisting.py check
elif [[ "$1" == bridge ]];then
    python -u paired/coexisting.py bridge "$2" "$SLURM_ARRAY_TASK_ID" 0 16384
else
    python -u paired/coexisting.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" 0
fi
date -u
