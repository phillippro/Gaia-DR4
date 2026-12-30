#!/bin/bash
#SBATCH --job-name=bd_cdnoise
#SBATCH --partition=cpu
#SBATCH --time=04:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1 CD_FREE=1
dataset=$1
if [[ $1 == build || $1 == check ]]; then dataset=$2; fi
if [[ $dataset == *seg* ]]; then export CD_SEGMENTS=1; else export CD_SEGMENTS=0; fi
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -fPIC -shared spectral/pair_fit.cpp -o lib/two_noise.tmp.so
 mv lib/two_noise.tmp.so lib/two_noise.so
 python -u spectral/free_noise.py check "$2"
elif [[ $1 == check ]];then
 python -u spectral/free_noise.py check "$2"
else
 python -u spectral/free_noise.py "$1" "$2" "$3" "$i" "$4" "$5"
fi
date -u
