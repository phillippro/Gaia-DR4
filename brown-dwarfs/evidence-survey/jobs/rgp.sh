#!/bin/bash
#SBATCH --job-name=bd_gpvel
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1 CD_FREE=1 CD_GP=1
if [[ $1 == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DCD_GENERAL -DCD_NOISE -DCD_GP -fPIC -shared spectral/pair_fit.cpp -o lib/two_gp.tmp.so
 mv lib/two_gp.tmp.so lib/two_gp.so
 CD_SEGMENTS=0 python -u spectral/rgp.py pub check
 CD_SEGMENTS=1 python -u spectral/rgp.py seg90 check
else
 if [[ $1 == *seg* ]];then export CD_SEGMENTS=1;else export CD_SEGMENTS=0;fi
 python -u spectral/rgp.py "$1" "$SLURM_ARRAY_TASK_ID" "$2" "${3:-0}"
fi
date -u
