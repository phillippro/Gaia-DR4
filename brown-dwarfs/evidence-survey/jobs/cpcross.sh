#!/bin/bash
#SBATCH --job-name=bd_cpcross
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-8%3
#SBATCH --mem=1750M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == "test" ]];then
 g++ -O3 -std=c++17 -fPIC -shared -fno-math-errno -DPHASE_SENSITIVITY gl229/closure.cpp -o gl229/extra.so
 python -u gl229/phase_checks.py test
else
 python -u gl229/phase_checks.py "$SLURM_ARRAY_TASK_ID"
fi
date -u
