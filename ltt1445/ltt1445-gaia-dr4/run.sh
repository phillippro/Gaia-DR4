#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
mkdir -p work
cd work
case "${1:-check}" in
  raw)
    python ../src/download.py
    python ../src/prep.py
    python ../src/psf.py
    ;;
  check|full)
    cp ../data/{A.txt,B.txt,C.txt,frames.csv} .
    ;;
  *) echo 'Use bash run.sh [check|full|raw]' >&2; exit 2 ;;
esac
g++ -O3 -ffast-math -shared -fPIC ../src/body.cpp -o body.so
python ../src/fit.py main > optimization.log
python ../src/check.py
if [[ ${1:-check} == check ]]; then exit 0; fi
for name in mainP exP blindP wideP nojP exlooseP mainN exN blindN; do
  direction=1
  if [[ $name == *N ]]; then direction=-1; fi
  echo "Sampling $name"
  python ../src/launch.py "$name" 41 "$direction" > "$name.log"
done
python ../src/summary.py mainP > summary.log
python ../src/modes.py mainP > modeslog
python ../src/scan.py mainP > scanlog
if [[ $1 == raw ]]; then python ../src/figs.py mainP; fi
