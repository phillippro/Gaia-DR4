#!/bin/bash
#SBATCH --job-name=bd_second
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == check ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fsyntax-only spectral/pair_fit.cpp
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_GP -fsyntax-only spectral/profile_control.cpp
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_GP -fPIC -shared spectral/alternate_profile.cpp -o lib/alternate_profile.tmp.so
    mv lib/alternate_profile.tmp.so lib/alternate_profile.so
    python -u spectral/multibody.py check
else
    python -u spectral/multibody.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
