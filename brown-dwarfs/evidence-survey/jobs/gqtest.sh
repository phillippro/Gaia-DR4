#!/bin/bash
#SBATCH --job-name=bd_gqpair
#SBATCH --partition=cpu
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2200M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared young/gqparts.cpp -o young/gqparts.so
python -u young/conditional.py 0 0 16
date -u
