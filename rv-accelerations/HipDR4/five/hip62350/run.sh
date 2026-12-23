#!/usr/bin/env bash
# Linux, Python 3.11+, Bash and a C++17 compiler. Use a clean checkout.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
(cd .. && g++ -O3 -ffast-math -fPIC -march=native -std=c++17 -shared kepler.cc -o kepler.so)
if [[ "${REBUILD_INPUTS:-0}" == 1 ]]; then
    (cd ../.. && bash build.sh)
    python build_input.py
    python -c "import numpy as np; np.savez('lightgrid.npz',grid=np.load('../input/62350.npz')['grid'])"
    python cadence.py
fi
python comparison.py
python fit.py
python summarize.py
python simulate.py
python refine.py
python validate.py
python locked.py
python stress.py
python trial_hybrid.py
python verify.py --kernel
python figures.py
python report.py
