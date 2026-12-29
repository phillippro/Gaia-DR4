#!/usr/bin/env bash
set -eu
export OPENBLAS_NUM_THREADS=1
python sample.py
python - <<'PY'
import pandas as pd
x=pd.concat([pd.read_csv(k+'.csv') for k in ('main','supp')])
assert len(x)==x.source_id.nunique()==1102
x.to_csv('parent.csv',index=False)
PY
mkdir -p astro fits res
python getal.py 0 12 3
python ingest.py
python fetch.py 3 1102
python full.py
python check.py
python retry.py
python tables.py
