#!/bin/bash
#SBATCH --job-name=bd_field
#SBATCH --partition=cpu
#SBATCH --time=03:50:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=surface
if [[ "$1" == build ]];then
 g++ -DBD_SURFACE -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/surface_new.so
 mv lib/surface_new.so lib/surface.so
 shift
fi
if [[ "$1" == summary ]];then
 shift
 python -u scripts/map_edges.py "$@"
else
 python -u scripts/map_fit.py "$@"
fi
