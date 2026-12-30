#!/bin/bash
#SBATCH --job-name=bd_hilltest
#SBATCH --partition=cpu
#SBATCH --time=00:12:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1400M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/physical.so
BD_LINKS=hill python scripts/physical.py test
date -u
