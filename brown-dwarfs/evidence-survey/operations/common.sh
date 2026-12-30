# shellcheck shell=bash
set -eo pipefail
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
module load gcc/12.3.0 python/3.11.7-gcc-12.3.0
source env/bin/activate
hostname
date -u

