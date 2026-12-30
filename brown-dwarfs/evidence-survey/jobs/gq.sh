#!/bin/bash
#SBATCH --job-name=bd_gq
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == test ]];then
 bash young/build.sh
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared young/gq.cpp -o young/gq.so
 python -u young/nested.py test
elif [[ "$1" == ratio ]];then
 python -u young/conditional.py "$SLURM_ARRAY_TASK_ID" "$2"
else
 i=$SLURM_ARRAY_TASK_ID
 python -u young/nested.py "$i" "$1" "$2"
fi
date -u
