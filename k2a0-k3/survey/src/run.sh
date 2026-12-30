#!/usr/bin/env bash
# Run one stage inside an existing allocation. SIDE is the split in input/sample.csv.
set -euo pipefail
cd "$(dirname "$0")/.."
case "${SIDE:-}" in
    0|1) ;;
    *) echo 'Set SIDE=0 or SIDE=1 in a separate working directory for each half.' >&2; exit 2 ;;
esac
if [ "$#" -lt 1 ]; then
    echo 'Usage: SIDE=0 bash src/run.sh src/driver.py al pilot survey' >&2
    exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export SLURM_CPUS_PER_TASK="${SLURM_CPUS_PER_TASK:-1}"
mkdir -p raw work output logs
exec python3 "$@"
