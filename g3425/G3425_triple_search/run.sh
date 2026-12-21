#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/source"
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=3
python register.py > register.log
python prep.py > prepare.log
python clean_data.py > sky.log
cp [567]*_*.npz clean/
cp scenarios.csv clean/
cxx=(g++ -O3 -fopenmp -march=native -ffast-math -fPIC -shared)
"${cxx[@]}" timecheck.cpp -o timecheck.so
cd clean
"${cxx[@]}" fast.cpp -o fast.so
"${cxx[@]}" argmax.cpp -o argmax.so
python -u engine.py > englog
python -u mc.py > nlog
python -u diag.py > diaglog
if [[ "${1:-}" == "check" ]]; then
  python ../../verify.py --rerun
  exit 0
fi
python -u recovery.py > reclog
python -u recover_period.py > perlog
python -u pixel.py > pxlog
python -u extra.py > extra.log
python -u checks.py > checks.log
python -u fine.py > fine.log
python summary.py > summary.log
python plots.py
python ../../verify.py --rerun
