#!/bin/sh
# Local tests. Run after building the three numerical libraries and preparing inputs.
set -eu
cd "$(dirname "$0")/.."
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLBACKEND=Agg
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PWD/work/dynamics/fonts}"
python3 -m compileall -q -x '(^|/)work/' .
python3 -m unittest -v test_calibration
(cd posterior && python3 -m unittest -v test_posterior test_gravity)
(cd dynamics && python3 -m unittest -v test_dynamics)
if [ "${1:-}" = "--unit" ]; then exit 0; fi
python3 inference/check_fit.py
python3 coralie/validate.py
python3 coralie/check_gp.py
python3 coralie/check_student.py
python3 coralie/bridge.py --test
echo "Completed dense-likelihood, orbit and regression checks."
