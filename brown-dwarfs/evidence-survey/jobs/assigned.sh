#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_GP -DCD_ASSIGN -fPIC -shared spectral/alternate_profile.cpp -o lib/assigned.tmp.so
    mv lib/assigned.tmp.so lib/assigned.so
    python -u spectral/assigned.py check
else
    python -u spectral/assigned.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
