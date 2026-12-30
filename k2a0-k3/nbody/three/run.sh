#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -ffast-math -shared -fPIC tree.cpp -o tree.so
if ! test -f ep0.npz || ! test -f spec0;then
 mkdir -p astro
 python aip.py
 python ep.py
fi
bash batch
for i in 0 1 2;do python swap.py "$i" >swap"$i";done
python spectral.py >updates
python summarize.py
python residual.py
python verify.py
: >stability.csv
: >random31.csv
python stable.py
python random31.py
python survivors.py
python paired.py
