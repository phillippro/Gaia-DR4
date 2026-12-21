#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
g++ -shared -fPIC -O3 orb.cpp -o orb.so
if [[ ${1:-} == --raw ]]; then
    python fetch.py
    python lc.py
    python compress.py
    python rotate.py >rotation.txt
    python position.py >position.txt
    python period.py >period.txt
fi
for run in base71 base89 circ71 circ89 pix71 loose71 off41 early41 late41 slow41 lowk41 highk41 loosecirc41 pixcirc41 shared41 sharedcirc41 spot41 spotcirc41 base122 off122; do
    echo "$run"
    python joint.py "${run%%[0-9]*}" "${run##*[!0-9]}" >"$run.log"
done
python stats.py base 71 >stats.txt
python prior.py >prior.txt
if [[ ${1:-} == --raw ]]; then python diag.py base 71; fi
