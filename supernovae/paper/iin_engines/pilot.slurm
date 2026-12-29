#!/bin/bash
#SBATCH --job-name=sn15da-pilot
#SBATCH --partition=cpu
#SBATCH --time=00:12:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH -o logs/pilot-%j.out
#SBATCH -e logs/pilot-%j.err
set -eo pipefail
umask 077
module load gcc/12.3.0
module list
export OMP_NUM_THREADS=1
hostname; date -u
g++ --version
sha256sum model.hpp smc.cpp inputs.dat > runner.sha
g++ -O3 -std=c++17 -Wall -Wextra smc.cpp -o smc
for model in 1 2 3 4 5; do
  ./smc "$model" 0 256 7 $((730000+model)) "results/pilot_$model"
done
./smc 4 1 256 7 730014 results/pilot_optical
date -u
