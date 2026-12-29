#!/bin/bash
set -eu
export OPENBLAS_NUM_THREADS=1
mkdir -p runs
g++ -std=c++17 -O3 -ffast-math -fPIC -shared tree.cpp -o tree.so
python restore.py
python sample.py 32 23 33 22 3 31 > samplog
python aligned.py > alignlog
python low.py 32 23 33 > lowlog
python diagnostics.py > diag
python bridge.py > bridges
python ratios.py > rlog
python increase.py > extra32
python effects.py > effect
python refine.py > fine
python screen.py > scrlog
python stable.py > stlog
python postlong.py > plog
python selected.py > selog
python near.py > nearlog
python extra.py > elog
python -c 'from stable import *;test((33,2,3500,.12,100000))'
python coplanar.py > colog
python target.py > targlog
python high.py > highlog
python branch.py > branchlog
python highbridge.py > extra_bridges
python checkbranch.py > branchcheck
python verifylong.py > verified
python ias.py > iaslog
python summary.py > statslog
python reports.py > rep
