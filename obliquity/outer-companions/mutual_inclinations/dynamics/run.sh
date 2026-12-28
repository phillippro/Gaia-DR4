#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-${TMPDIR:-/tmp}/mpl_obliq_dr4}"
case "${1:-all}" in
  all|--check) ;;
  *) echo "Usage: sh run.sh [--check]" >&2; exit 2 ;;
esac
shasum -a 256 --quiet -c inputs.sha256
if [ "${1:-all}" = all ]; then
    python3 -u replay.py >replay.log
    python3 -u reach.py >reach.log
    python3 -u replay.py --subjovian >small.log
    for task in conditional cone orbits projected mass rates wide curvature neighbors binary continuous matched; do
        echo "Running $task"
        python3 -u "$task.py" >"$task.log"
    done
    python3 figure.py
    python3 -u verify.py >verification.log
    cat verification.log
else
    python3 -u verify.py
fi
