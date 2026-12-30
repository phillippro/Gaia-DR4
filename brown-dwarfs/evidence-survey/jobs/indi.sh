#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared indi/reflex.cpp -o lib/indi.tmp.so
    mv lib/indi.tmp.so lib/indi.so
    python -u indi/model.py
else
    python -u indi/"$1".py "$SLURM_ARRAY_TASK_ID" "${@:2}"
fi
date -u
