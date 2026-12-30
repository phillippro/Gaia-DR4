#!/bin/bash
#SBATCH --job-name=bd_flexbuild
#SBATCH --partition=cpu
#SBATCH --time=00:12:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1400M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
g++ -DBD_CONTAMINATION -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/flex.so
BD_LINKS=flex python scripts/hierarchy.py verify
date -u
