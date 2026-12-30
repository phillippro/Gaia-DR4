#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
workers=${WORKERS:-4}
mkdir -p results
python3 scripts/restore.py "$@"
if [ "$(uname -s)" = Darwin ]; then
  c++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -std=c++17 -O3 -fPIC -shared work/six/tree.cpp -o work/six/tree.so
else
  c++ -std=c++17 -O3 -fPIC -shared work/six/tree.cpp -o work/six/tree.so
fi
python3 scripts/select_field.py
python3 scripts/controls.py
python3 scripts/validate.py --check
if [ "${1:-}" != "--check" ]; then
  python3 scripts/validate.py --workers "$workers" --cap 160
  python3 scripts/validate.py --workers "$workers" --cap 320
  python3 scripts/scan_check.py
  python3 scripts/paired.py
fi
python3 scripts/score.py
python3 scripts/diagnostics.py
if [ "${1:-}" != "--check" ]; then python3 scripts/dynamics.py; fi
python3 scripts/verify.py
if [ "${REPORT:-0}" = 1 ]; then python3 scripts/report.py; fi
