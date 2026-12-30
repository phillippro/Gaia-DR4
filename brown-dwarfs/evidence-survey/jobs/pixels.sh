#!/bin/bash
#SBATCH --job-name=bd_pixels
#SBATCH --partition=cpu
#SBATCH --time=00:38:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared multiples/shift.cpp -o lib/shift.tmp.so
    mv lib/shift.tmp.so lib/shift.so
    python -u multiples/pixels.py
    python -u multiples/pixels.py full test 3 8
else
    python -u multiples/pixels.py "$1" "$2" "$i" "$3"
fi
date -u
