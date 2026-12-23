#!/bin/bash
set -eu
mkdir -p runs
export NNET=2
for row in '12 L dark 100 1000 5000' '12 L ms 100 900 4000' '12 S dark 100 900 4000' '17 L dark 100 1100 5500' '17 L ms 100 1100 5000';do
  echo "$row"
done | xargs -P "${JOBS:-3}" -n6 python -u run.py
python analyse.py 12L_dark 12L_ms 12S_dark 17L_dark 17L_ms
