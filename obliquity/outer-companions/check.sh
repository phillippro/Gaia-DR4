#!/bin/sh
# Offline consistency checks and a deterministic replay of the catalogue screen.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/mpl_obliq_dr4}"
python3 -c 'import sys; sys.exit(0 if __debug__ else "Checks require Python assertions. Unset PYTHONOPTIMIZE.")'
echo 'Checking saved outputs and catalogue inputs'
shasum -a 256 --quiet -c outputs.sha256
python3 -u verify.py
echo 'Checking Gaia epoch scores and selection'
(cd epoch_study && shasum -a 256 --quiet -c inputs.sha256 && sh run.sh --check)
echo 'Checking mutual inclinations and fitted orbits'
sh mutual_inclinations/run.sh --check
echo 'Checking perturber simulations'
sh mutual_inclinations/dynamics/run.sh --check
shasum -a 256 --quiet -c outputs.sha256
echo 'All four stages passed.'
