#!/bin/bash
#SBATCH --job-name=bd_twin
#SBATCH --partition=cpu
#SBATCH --time=03:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2050M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared twins/coupled.cpp -o lib/twins.partial.so
  mv lib/twins.partial.so lib/twins.so
  python -u twins/check.py base,robust,proposal,solo,mix,strict,all,median,gaia,hst,blue,noRV,short,long
elif [[ $1 == bridge ]];then
  python -u twins/search.py bridge "$2" "$i" "$3"
else
  python -u twins/search.py "$1" "$i" "$2" "$3"
fi
date -u
