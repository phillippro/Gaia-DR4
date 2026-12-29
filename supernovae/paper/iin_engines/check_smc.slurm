#!/bin/bash
#SBATCH --job-name=sn15da-sanity
#SBATCH --partition=cpu
#SBATCH --time=00:05:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH -o logs/sanity-%j.out
#SBATCH -e logs/sanity-%j.err
set -eo pipefail
umask 077
module load gcc/12.3.0
sha256sum --check runner.sha
g++ -std=c++17 -Wall -Wextra -O3 -o test_smc test_smc.cpp
./test_smc > sampler_check.csv
cat sampler_check.csv
