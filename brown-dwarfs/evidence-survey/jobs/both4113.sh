#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=06:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == check ]];then
  g++ -DBD_MORE -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/three.partial.so
  mv lib/three.partial.so lib/three.so
fi
BD_LINKS=three python -u scripts/both4113.py "$1" "$SLURM_ARRAY_TASK_ID"
