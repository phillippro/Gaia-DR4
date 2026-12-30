#!/bin/bash
#SBATCH --job-name=bd_al189
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == red_* ]];then
  export AL_SAMPLE=red
  set -- "${1#red_}" "${@:2}"
fi
if [[ $1 == build ]];then
  g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared al189/both.cpp -o lib/al189.partial.so
  mv lib/al189.partial.so lib/al189.so
  python -u al189/check.py
elif [[ $1 == mean ]];then
  mkdir -p al189/field
  python -u al189/mean_track.py
elif [[ $1 == calibrate ]];then
  python -u al189/common.py "$i" "$2" ${3:+check}
elif [[ $1 == field ]];then
  python -u al189/field_filter.py "$i" "$2"
elif [[ $1 == clockgrid ]];then
  python -u al189/clock_grid.py
elif [[ $1 == cross ]];then
  python -u al189/cross.py "$2"
elif [[ $1 == noise ]];then
  python -u al189/clock_noise.py "$2" "${3:-check}" "$i"
elif [[ $1 == checkmore ]];then
  python -u al189/check.py --more
elif [[ $1 == compare ]];then
  python -u al189/compare.py "$i" "$2" "$3"
else
  python -u al189/fit.py "$1" "$2" "$i" "$3" "$4"
fi
date -u
