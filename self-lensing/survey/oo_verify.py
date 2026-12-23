import base64
import sys

import numpy as np
import pandas as pd

from oo_draw import draw, orbit

x = pd.read_csv(sys.argv[1])
rng = np.random.default_rng(0)
rat = []
for row in x.itertuples():
    c = np.eye(7)
    c[np.tril_indices(7, -1)] = np.frombuffer(base64.b64decode(row.oo_corr), ">f4")
    c = c + c.T - np.eye(7)
    vals, vec = np.linalg.eigh(c)
    scales = np.array([row.sP, row.se, row.sphi, row.sA, row.sB, row.sF, row.sG])
    center = np.array([row.P, row.e, row.phi, row.A, row.B, row.F, row.G])
    dx = np.diag(scales) * 1e-5
    deriv = (orbit(center + dx, row.w) - orbit(center - dx, row.w)) / (2e-5)
    ss = np.sqrt(np.diag(deriv.T @ c @ deriv))
    rat.append([vals[0], *(ss / np.array([row.sP, row.se, row.si, row.sw, row.stp]))])
    draw(row, 3, rng)
print(
    pd.DataFrame(rat, columns=["eig", "period", "ecc", "i", "w", "tp"]).describe(
        percentiles=[0.01, 0.5, 0.99]
    )
)
rat = np.asarray(rat)
assert np.all(np.isfinite(rat)) and np.all(rat[:, 0] > -1e-5)
# Float32 off-diagonals can affect inclinations of near-circular orbits.
assert np.max(np.abs(rat[:, [1, 2, 4, 5]] - 1.0)) < 1e-4
assert np.max(np.abs(rat[:, 3] - 1.0)) < 5e-3
