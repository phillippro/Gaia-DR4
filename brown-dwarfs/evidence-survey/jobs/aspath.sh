#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=03:55:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2650M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_GP -DCD_ASSIGN -fPIC -shared spectral/assigned_batch.cpp -o lib/assign_batch.tmp.so
    mv lib/assign_batch.tmp.so lib/assign_batch.so
    python -u spectral/temper_assignment.py check
else
    python -u spectral/temper_assignment.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
