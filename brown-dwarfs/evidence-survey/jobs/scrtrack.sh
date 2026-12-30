#!/bin/bash
#SBATCH --job-name=bd_scrtrack
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ $1 == build ]];then
 g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared resolved/both.cpp -o lib/scr_track.tmp.so
 mv lib/scr_track.tmp.so lib/scr_track.so
 python -u resolved/track.py test checked_track.csv
elif [[ $1 == check ]];then
 python -u resolved/track.py test checked_relax.csv
else
 python -u resolved/track.py "$SLURM_ARRAY_TASK_ID" "$1"
fi
date -u
