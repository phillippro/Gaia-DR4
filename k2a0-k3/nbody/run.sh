#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1
python coeff.py
g++ -O3 -fPIC -shared -march=native -ffast-math orbit.cpp -o orbit.so
bash jobs.sh
for k in 3 22 31;do for i in 3 4;do python extra.py "$k" "$i" > "out${k}_$i" & done;done
wait
for k in 3 22;do for i in 1 2 3 4;do python improve.py "$k" "$i" > "imp${k}_$i" & done;done
wait
python test41.py > testlog
python checkdyn.py > dynlog
python blend.py > blendlog
python compare.py > comlog
python inspect_peak.py
