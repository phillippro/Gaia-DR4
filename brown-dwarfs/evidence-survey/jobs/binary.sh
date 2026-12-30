#!/bin/bash
#SBATCH --job-name=bd_binary
#SBATCH --partition=cpu
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-16%7
#SBATCH --mem=1900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == "test" ]];then
 g++ -O3 -std=c++17 -fPIC -shared -fno-math-errno gl229/closure.cpp -o gl229/closure.so
 python -u gl229/binary.py test
else
 python -u gl229/binary.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
