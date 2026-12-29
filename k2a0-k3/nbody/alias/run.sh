#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
(cd ../six && g++ -std=c++17 -O3 -ffast-math -fPIC -shared tree.cpp -o tree.so && python restore.py)
if [ ! -f EPOCH_PHOTOMETRY.fits ] || [ ! -f lc25.fits ];then python retrieve.py;fi
(cd ../follow && python getfits.py)
python -c "import numpy as np,json;np.savez('seeds.npz',**json.load(open('seeds.json')))"
python base.py > blog
python scan.py > scanlog
python stress.py > stresslog
python cal.py > callog
python robust.py > roblog
python auxiliary.py > auxlog
python spectral.py > speclog
python brackett.py
python leakage.py > leaklog
python phot.py > phlog2
python rotation.py > rotlog
python rotcheck.py > redlog
python rot_global.py > globlog
python harmonic.py > harmout
