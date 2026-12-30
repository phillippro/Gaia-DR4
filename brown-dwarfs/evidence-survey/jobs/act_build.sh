#!/bin/bash
#SBATCH --job-name=bd_actcheck
#SBATCH --partition=cpu
#SBATCH --time=00:28:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2200M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DBD_MORE -DBD_ACTIVITY -fPIC -shared lib/orbit.cpp -o lib/activity.tmp.so
mv lib/activity.tmp.so lib/activity.so
python -u gl229/spin.py
date -u
