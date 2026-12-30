#!/bin/bash
#SBATCH --job-name=bd_mass
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2750M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_MJ=1
case "$2" in
 newseason|season|order6) export BD_LINKS=flex;;
 jul|both|noB) export BD_LINKS=fringe;;
 *) exit 2;;
esac
if [[ $1 == build ]];then
 for v in flex fringe; do
  if [[ "$v" == "flex" ]];then opt=-DBD_CONTAMINATION;else opt=-DBD_FRINGE;fi
  g++ "$opt" -DBD_ABSOLUTE_MASS -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/mj_$v.so
 done
 python -u scripts/mass_fit.py check "$2"
elif [[ $1 == check ]];then
 python -u scripts/mass_fit.py check "$2"
else
 python -u scripts/mass_fit.py "$1" "$2" "$SLURM_ARRAY_TASK_ID" "$3"
fi
date -u
