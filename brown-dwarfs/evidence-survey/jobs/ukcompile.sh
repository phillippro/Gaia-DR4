#!/bin/bash
#SBATCH --job-name=bd_ukBuild
#SBATCH --time=00:05:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --partition=cpu
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
g++ -std=c++17 -O3 -Wall -ffp-contract=off -fno-math-errno -fPIC -shared cold/us_boxes.cpp -o cold/us_boxes.so
test -s cold/us_boxes.so
date -u
