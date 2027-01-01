#!/bin/bash
#SBATCH --job-name=l16-2filter
#SBATCH --partition=amdlow
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --mem-per-cpu=1800M
#SBATCH --output=work/run-%j.log
set -eu
umask 077
export PATH="$HOME/anaconda3/bin:$PATH"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$PWD/work/mpl"
export PYTHONHASHSEED=0
hostname
date -u
exec python3.10 -u "$@"
