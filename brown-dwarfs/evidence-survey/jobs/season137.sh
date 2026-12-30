#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=04:15:00
#SBATCH --mem=3550M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$*" == *bad* ]]; then export BD_BADNIGHT=1; fi
if [[ "$1" = badtest ]]; then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DBD_SURFACE -DBD_MORE -DBD_ACTIVITY -DBD_BADNIGHT -fPIC -shared lib/orbit.cpp -o lib/badnight.tmp.so
  mv lib/badnight.tmp.so lib/badnight.so
  python -u scripts/badnight.py test
elif [[ "$1" = badprob ]]; then
  python -u scripts/badnight.py "$SLURM_ARRAY_TASK_ID" "${@:2}"
elif [[ "$1" = test ]]; then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -DBD_SURFACE -DBD_MORE -DBD_ACTIVITY -fPIC -shared lib/orbit.cpp -o lib/season.tmp.so
  mv lib/season.tmp.so lib/season.so
  python -u scripts/season137.py test
elif [[ "$1" = influence || "$1" = inspect ]]; then
  action=$1
  shift
  python -u "scripts/${action}137.py" "$SLURM_ARRAY_TASK_ID" "$@"
elif [[ "$1" = fit ]]; then
  shift
  python -u scripts/season137.py fit "$SLURM_ARRAY_TASK_ID" "$@"
else
  python -u scripts/season_edges.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
