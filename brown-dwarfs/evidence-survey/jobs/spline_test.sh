#!/bin/bash
#SBATCH --job-name=bd_uvtest
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3600M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
if [[ $1 == build ]];then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared gravity/spline_kernel.cpp -o gravity/spline_kernel.partial.so
  mv gravity/spline_kernel.partial.so gravity/spline_kernel.so
  shift
fi
python -u gravity/validate_splines.py "$@"
date -u
