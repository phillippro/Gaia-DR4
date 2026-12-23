#!/usr/bin/env bash
# Offline replay in the interstellar-objects project.
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python3 start.py --fit
for task in robust field evidence ground_search validate_ground pixels summary_table figures; do
    python3 "phase2/src/$task.py"
done
python3 phase2/tests/test_review.py
python3 phase2/src/report_cn.py
