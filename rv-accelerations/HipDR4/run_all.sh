#!/usr/bin/env bash
# Leave the published results untouched. Rerun in a new directory with no fit caches.
set -eu
cd "$(dirname "$0")"
if [ -f SHA256SUMS ]; then
  out=${1:-work}
  mkdir -- "$out"
  cp -R -- *.py *.sh orbit.cpp hip al knownbin phot vel spectra previous_report.pdf \
      frame.json parent.csv acc_full.parquet "$out/"
  cd "$out"
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
bash build.sh
python make_dark.py
bash build_dark.sh
bash profile_build.sh
python test_orbit.py
python joint.py al
python joint.py cat
python assess.py
python profiles.py
python nohip.py
python wild.py
python collect.py
python export.py
if [ -f spectra/hires_matches.csv ] && [ -f spectra/harps_matches.csv ]; then
  python spectra/short.py
else
  test -s spectra/fast.csv && test -s spectra/nightly.csv
fi
python spectra/rvtest.py
python spectra/check_dark.py
python follow.py
python figures.py
python report.py
