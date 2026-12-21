#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python analyze.py > results.txt
python check.py > checklog
python figure.py
python joint.py
python summarize.py 10
python multi.py
python robust.py
python verify.py > verify.txt
python visualize.py
python joint.py 1 1
python summarize.py 11
python multi.py 1 1
python test_results.py
