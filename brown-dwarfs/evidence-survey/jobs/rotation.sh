#!/bin/bash
#SBATCH --job-name=bd_rot
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_SPIN=1
if [[ $1 == check ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DBD_MORE -DBD_ACTIVITY -DBD_SPIN -fPIC -shared lib/orbit.cpp -o lib/spin.tmp.so
 mv lib/spin.tmp.so lib/spin.so
fi
python -u scripts/rotation.py "$1" "$SLURM_ARRAY_TASK_ID"
date -u
