#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
python fetch.py
python orbit.py
python simulate.py
python curvature.py
python search.py
python show.py
