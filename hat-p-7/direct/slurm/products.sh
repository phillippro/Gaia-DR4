#!/bin/bash
#SBATCH -N 1
#SBATCH -p cpu
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%j.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0 python/3.11.7-gcc-12.3.0
python3 slurm/products.py "$@"
