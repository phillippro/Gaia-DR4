#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=05:30:00
#SBATCH --mem=7400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LOCATION=1
if [[ "$1" == build ]]; then
    for file in surface season badnight; do
        flags="-DBD_SURFACE -DBD_LOCATION"
        if [[ "$file" != surface ]];then flags="$flags -DBD_MORE -DBD_ACTIVITY"; fi
        if [[ "$file" == badnight ]];then flags="$flags -DBD_BADNIGHT"; fi
        g++ $flags -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o "lib/loc_${file}.tmp.so"
        mv "lib/loc_${file}.tmp.so" "lib/loc_${file}.so"
    done
else
    export BD_LINKS=surface
    if [[ "$1" == path || "$1" == test ]];then
        python -u scripts/location_paths.py "$@"
    else
        python -u scripts/field_location.py "$@"
    fi
fi
date -u
