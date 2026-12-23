#!/usr/bin/env bash
# Run from the archive root on Linux. No upstream data needed for these calculations.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p cache logs results
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python tests/check.py --fit
if [ "${1:-}" = "--full" ]; then
  python src/prepare.py >logs/prepare.log
  python src/fit.py >logs/coarse.log
  python src/fit.py --fine >logs/fine.log
  python src/fit.py --strict >logs/strict.log
  python src/ground.py >logs/ground.log
  python src/control.py >logs/control.log
  python src/joint.py >logs/joint.log
fi
for job in motion shifted_stars summary_af recurrence actual_scan ps1 ps1_extra ps1_iso ztf ztf_verify catalogue; do
  echo "Running ${job}"
  python "src/${job}.py" > "logs/${job}.log"
done
python tests/check.py
python src/report.py
