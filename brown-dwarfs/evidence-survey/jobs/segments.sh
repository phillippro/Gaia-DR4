#!/bin/bash
#SBATCH --job-name=bd_segments
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1 CD_FREE=1 CD_SEGMENTS=1
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_SEGMENTS -fPIC -shared spectral/pair_fit.cpp -o lib/two_segments.tmp.so
 mv lib/two_segments.tmp.so lib/two_segments.so
 python -u spectral/free_noise.py check "$2"
elif [[ $1 == check ]];then
 python -u spectral/free_noise.py check "$2"
else
 list=($1)
 python -u spectral/free_noise.py "${list[i/8]}" "$2" grouped "$((i%8+4*${4:-0}))" "$3" 0
fi
date -u
