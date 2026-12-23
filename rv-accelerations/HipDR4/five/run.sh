#!/usr/bin/env bash
# Run in a clean checkout. The named output directories cache independent runs.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
g++ -O3 -ffast-math -fPIC -march=native -std=c++17 -shared kepler.cc -o kepler.so
python test_likelihood.py
python bayes.py --workers 7 --n 1800 --steps 24 --repeat 3
python bayes.py --out calibrated --mode cal --workers 4 --stars 62350 70253 --n 2400 --steps 28 --repeat 3 --first 5
python extended.py
python windows.py
python imagefit.py
python mixed.py
python posterior.py --preview
python robust.py
python omit.py
python posterior.py
python diagnostics.py
python robust.py
python figures.py
python report.py
python verify.py
