"""Check individual CCDs at fixed ephemerides and compare nearby off-pulse visits."""

import numpy as np
import pandas as pd

from followup import A, B
from orbit import C5, C6, base
from signals import Series


def get(sid, p, tc, dh):
    d = Series(sid, dh, p)
    t = d.t[: d.ng]
    dt = (t - tc + p / 2) % p - p / 2
    selected = abs(dt * 24) < dh / 2
    if not selected.any():
        selected[np.argmin(abs(dt))] = True
    _a, w, tid, f, good, _flags = d.g
    mean = d.y[: d.ng] * d.s[: d.ng]
    rows = []
    for j in np.where(selected)[0]:
        idx = np.where((abs(t - t[j]) < 1.0) & (abs(dt * 24) > dh * 0.6) & (t != t[j]))[
            0
        ]
        u = d.s[idx] ** -2
        local = mean[j] - np.average(mean[idx], weights=u) if len(idx) else np.nan
        serr = np.hypot(d.s[j], u.sum() ** -0.5) if len(idx) else np.nan
        z = f[j, good[j]]
        v = w[j, good[j]]
        loo = mean[j] + (np.sum(z * v) - z * v) / (1 - v) - np.sum(z * v)
        rows.append(
            {
                "source_id": sid,
                "transit_id": tid[j],
                "btjd": t[j],
                "cycle": round((t[j] - tc) / p),
                "delta_h": dt[j] * 24,
                "n_af": len(v),
                "inside": abs(dt[j] * 24) < dh / 2,
                "excess_ppm": mean[j],
                "err_ppm": d.s[j],
                "min_drop1": loo.min(),
                "max_drop1": loo.max(),
                "nearby": len(idx),
                "local_ppm": local,
                "local_err": serr,
            }
        )
    return rows


if __name__ == "__main__":
    r = get(A, 10.2985747, 3271.875553, 2.0) + get(B, 16.618589, 3679.654413, 3.35)
    for t in pd.read_csv(base.parent / "data/targets.csv").itertuples():
        if t.source_id in (C5, C6):
            r += get(t.source_id, t.P, t.tc, 4.784 if t.source_id == C5 else 5.798)
    v = pd.DataFrame(r)
    v.to_csv(base / "results/fixed_af.csv", index=False)
    print(v.round(3).to_string(index=False))
    q = v[v.source_id == B]
    w = q.err_ppm**-2
    print(
        "Weighted mean with per-transit empirical error floor",
        np.average(q.excess_ppm, weights=w),
        w.sum() ** -0.5,
    )
