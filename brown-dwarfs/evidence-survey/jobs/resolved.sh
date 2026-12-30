#!/bin/bash
#SBATCH --job-name=bd_scr
#SBATCH --partition=cpu
#SBATCH --time=03:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2050M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared resolved/both.cpp -o lib/scr.partial.so
  mv lib/scr.partial.so lib/scr.so
  python -u resolved/check.py
elif [[ $1 == subtest ]];then
  python -u resolved/subpair.py check
elif [[ $1 == subpair ]];then
  python -u resolved/subpair.py "$2" "$3" "$i" "$4"
elif [[ $1 == bridge ]];then
  python -u resolved/search.py bridge "$2" "$i" "$3"
else
  python -u resolved/search.py "$1" "$i" "$2" "$3"
fi
date -u
