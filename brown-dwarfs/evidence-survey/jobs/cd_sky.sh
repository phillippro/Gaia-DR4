#!/bin/bash
#SBATCH --job-name=bd_cdsky
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1 CD_MASKS=1
i=$SLURM_ARRAY_TASK_ID
if [[ "$1" == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -fPIC -shared spectral/pair_fit.cpp -o lib/two_masked.tmp.so
 mv lib/two_masked.tmp.so lib/two_masked.so
 python -u spectral/attribution.py test "$2"
elif [[ "$1" == test ]];then
 python -u spectral/attribution.py test "$2"
else
 python -u spectral/attribution.py "$1" "$2" "$i"
fi
date -u
