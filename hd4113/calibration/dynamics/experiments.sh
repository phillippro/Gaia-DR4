#!/bin/sh
set -eu
cd "$(dirname "$0")"
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for mode in past cold
do
    for fit in global nohip
    do
        python3 secular.py "$fit" "$mode" --tol 2e-12
    done
done
for fit in global nohip
do
    for mode in newton quad future
    do
        python3 secular.py "$fit" "$mode" --count 3360 --tol 2e-12
    done
    for radius in 02 05
    do
        python3 secular.py "$fit" past --count 3360 --tol 2e-12 --qstop "0.$radius" --output "${fit}_q$radius"
    done
    python3 secular.py "$fit" past --count 3360 --tol 2e-12 --years 50000000 --output "${fit}_50Myr"
done
