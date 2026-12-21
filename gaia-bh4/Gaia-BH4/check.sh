#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
for d in joint injection bh4; do
    src=qk
    if [[ $d == bh4 ]]; then src=orb; fi
    (cd "$d" && g++ -O3 -shared -fPIC "$src.cpp" -o "$src.so")
done
(cd joint && for n in 1 22 4; do python validate.py "$n"; done)
(cd injection && python - <<'PY'
from sim import load
import numpy as np
for n in (22, 4):
    x, w = load(n)
    assert x.shape == (len(w),12) and np.isclose(w.sum(),1)
    assert np.isfinite(x).all() and (w >= 0).all()
    print(n, len(w), "posterior draws")
PY
)
cd bh4
cmp a4 ../joint/a4
cmp v4 ../joint/v4
for mode in base circ shared pix spot; do
python - "$mode" 71 <<'PY'
import joint as j
import numpy as np
assert j.A.shape == (103,6) and j.V.shape == (26,4)
assert j.data.shape == (8,96)
v = j.posterior(j.ini[None,:])
assert np.isfinite(v).all()
print(j.mode, v)
PY
done
