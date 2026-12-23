#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python assemble.py
python prepare.py
python make_view.py
python make_view_en.py
python verify.py
