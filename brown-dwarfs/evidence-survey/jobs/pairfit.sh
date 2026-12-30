#!/bin/bash
#SBATCH --job-name=bd_2host
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared spectral/pair_fit.cpp -o lib/two.tmp.so
 mv lib/two.tmp.so lib/two.so
 python -u spectral/pair_fit.py check "$2"
elif [[ $1 == check ]];then
 python -u spectral/pair_fit.py check "$2"
else
 python -u spectral/pair_fit.py "$1" "$2" "$SLURM_ARRAY_TASK_ID" "$3"
fi
date -u
