#!/bin/bash
#SBATCH --job-name=bd_wideCD
#SBATCH --partition=cpu
#SBATCH --time=03:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2250M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -fPIC -shared spectral/pair_fit.cpp -o lib/two_wide.tmp.so
 mv lib/two_wide.tmp.so lib/two_wide.so
 python -u spectral/full_control.py "$2"
elif [[ $1 == check ]];then
 python -u spectral/full_control.py "$2"
else
 if [[ $4 == contrast ]];then
    for j in 0 1 2 3;do
       python -u spectral/pair_fit.py "$1" "$2" "$((i*4+j))" "$3"
    done
 elif [[ $4 == pair ]];then
    for j in 2 3;do
       python -u spectral/pair_fit.py "$1" "$2" "$((i*4+j))" "$3"
    done
 else
    python -u spectral/pair_fit.py "$1" "$2" "$i" "$3"
 fi
fi
date -u
