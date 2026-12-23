#!/bin/bash
#SBATCH --job-name=l16gaia
#SBATCH --partition=64c512g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --time=01:15:00
#SBATCH --output=work/gaia-%j.log
set -eu
umask 077
module load gcc/12.3.0 miniconda3/24.7.1
module list
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export REFIT_COMPILER="$(g++ --version | head -1)"
export CXXFLAGS="-O3 -std=c++17 -Wall -Wextra -fPIC -march=native"
make engine.so
python3 -u campaign.py --workers "$SLURM_CPUS_PER_TASK" --data work/gaia.npz \
    --out work/gaia --periods 100 214.48 300 365.25 --null 10000 --holdout 2500 \
    --target 1500 --regular 600 --coarse
