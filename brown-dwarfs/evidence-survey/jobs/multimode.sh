#!/bin/bash
#SBATCH --job-name=bd_frjoint
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=fringe
if [[ $1 == build ]];then
 g++ -DBD_FRINGE -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/fringe.so
 shift
 python -u scripts/fringe.py check "$@"
elif [[ $1 == check ]];then
 python -u scripts/fringe.py "$@"
elif [[ $1 == summary ]];then
 shift
 python -u scripts/fringe_scores.py "$@"
else
 python -u scripts/fringe.py "$1" "$2" "$3" "$SLURM_ARRAY_TASK_ID" "${4:-640}"
fi
date -u
