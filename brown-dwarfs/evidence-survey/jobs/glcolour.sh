#!/bin/bash
#SBATCH --job-name=bd_glcolour
#SBATCH --partition=cpu
#SBATCH --time=05:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more GJ_PHASES=all GJ_CLOCK=bary
if [[ $1 == build ]];then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared gl229/chromatic.cpp -o gl229/chromatic.partial.so
  mv gl229/chromatic.partial.so gl229/chromatic.so
  python -u gl229/colours.py check
else
  python -u gl229/colours.py "$1" "$SLURM_ARRAY_TASK_ID" "${2:-644}"
fi
date -u
