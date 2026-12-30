#!/bin/bash
#SBATCH --job-name=bd_wide
#SBATCH --partition=cpu
#SBATCH --time=03:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared wide/paired.cpp -o lib/wide.partial.so
  mv lib/wide.partial.so lib/wide.so
  python -u wide/verify.py
elif [[ $1 == longcheck ]];then
  python -u wide/verify.py --long
elif [[ $1 == hipcheck ]];then
  python -u wide/verify.py --hip
elif [[ $1 == analysis ]];then
  python -u wide/analysis.py "$2" "$3" "$i"
else
  python -u wide/infer.py "$1" "$2" "$3" "$i" "$4" "$5"
fi
date -u
