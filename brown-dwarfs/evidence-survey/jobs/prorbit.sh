#!/bin/bash
#SBATCH --job-name=bd_shape
#SBATCH --partition=cpu
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == check ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_GP -fPIC -shared spectral/profile_control.cpp -o lib/profiles.partial.so
    mv lib/profiles.partial.so lib/profiles.so
    python -u spectral/profile_orbit.py "$@"
else
    python -u spectral/profile_orbit.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
