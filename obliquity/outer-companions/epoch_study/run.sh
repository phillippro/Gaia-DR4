#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/mpl_obliq_dr4}"
case "${1:-all}" in
  --check) exec python3 -u validate.py ;;
  --raw)
    for f in raw/epoch.vot.gz raw/initial.csv
    do
      [ -r "$f" ] || { echo "Missing optional input $f. See METHODS.md" >&2; exit 2; }
    done
    # Audit the optional reduction in a temporary directory. Keep the archived
    # gzip header intact so checksums in downstream analyses still work.
    python3 -u validate.py --raw
    ;;
  all) ;;
  *) echo "Usage: sh run.sh [--check | --raw]" >&2; exit 2 ;;
esac
mkdir -p results logs
for stage in census calibrate stress orbits robustness nonannual association finalize limits plot validate
do
  echo "Running $stage"
  python3 -u "$stage.py" > "logs/$stage.log" 2>&1 || { tail -25 "logs/$stage.log"; exit 1; }
done
cat logs/validate.log
