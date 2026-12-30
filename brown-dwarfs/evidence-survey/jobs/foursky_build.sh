#!/bin/bash
#SBATCH --job-name=bd_skyBuild
#SBATCH --time=00:05:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
g++ -std=c++17 -O3 -Wall -ffp-contract=off -fno-math-errno -fPIC -shared cold/sky_four.cpp -o cold/sky_four_fast.so
test -s cold/sky_four_fast.so
date -u


