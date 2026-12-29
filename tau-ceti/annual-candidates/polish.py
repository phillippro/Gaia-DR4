"""Resolve unconverged local diagnostics with a bounded simplex."""

import pandas as pd, numpy as np
from scipy.optimize import minimize
from fit import matrices, H, proj, derived

v = pd.read_csv("visits.csv.gz")
a = pd.read_csv("joint.csv").set_index("source_id")
q = pd.read_csv("local.csv")
for k in q.index[~q.success]:
    sid = q.at[k, "source_id"]
    d = v[v.source_id == sid]
    X = matrices(d)[0][q.at[k, "model"]]
    t = d.tb.values - d.tb.mean()
    l = np.sin(d.psi.values)
    m = np.cos(d.psi.values)
    y = d.y.values
    P0 = a.at[sid, "P"]

    def matrix(z):
        return np.c_[X, H(t, l, m, *z)]

    def objective(z):
        return np.sum(proj(matrix(z), y) ** 2)

    start = q.loc[k, ["P", "e", "phase"]].values.astype(float)
    sol = minimize(
        objective,
        start,
        bounds=[(0.95 * P0, 1.05 * P0), (0, 0.97), (None, None)],
        method="Nelder-Mead",
        options={"maxiter": 5000, "xatol": 1e-8, "fatol": 1e-10},
    )
    if sol.success and sol.fun <= objective(start) + 1e-9:
        b = np.linalg.lstsq(matrix(sol.x), y, rcond=None)[0]
        P, e, w = sol.x
        amp, inc, M = derived(b, P, a.at[sid, "M1"])
        bic = len(y) * np.log(np.sum(proj(X, y) ** 2) / sol.fun) - 7 * np.log(len(y))
        q.loc[k, ["P", "e", "phase", "bic", "mass", "i", "plx", "success", "edge"]] = [
            P,
            e,
            w,
            bic,
            M,
            inc,
            b[4],
            True,
            abs(P / P0 - 1) > 0.04999 or e > 0.96999,
        ]
q.to_csv("local.csv", index=False)
print(q.success.sum(), q.edge.sum())
