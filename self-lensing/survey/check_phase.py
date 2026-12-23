"""Check fixed public ephemerides in actual AF transits and wrong-phase TESS sectors."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from followup import A, B, base, diff
from signals import Series


def local(q, c, h):
    u = q.t.to_numpy()
    ii = np.searchsorted(u, [c - h * 1.8, c + h * 1.8])
    k = slice(*ii)
    t = u[k]
    f = q["flux"].to_numpy()[k]
    off = abs(t - c) > 0.65 * h
    if off.sum() < 6:
        return np.nan
    x = q.cx.to_numpy()[k]
    y = q.cy.to_numpy()[k]
    ok = np.hypot(x - np.median(x[off]), y - np.median(y[off])) < 0.05
    return diff(1e6 * (f[ok] - 1), t[ok], c, h)[0]


def test(sid, P, tc, dh, tab, ev):
    h = dh / 24
    d = Series(sid, dh, P)
    dt = (d.t[: d.ng] - tc + P / 2) % P - P / 2
    j = np.argmin(abs(dt))
    where = (ev.source_id == sid) & (ev.ephem == "published") & (ev.aperture == "ap5")
    chosen = ev[where]
    null = []
    rng = np.random.default_rng(20261223)
    for sec, grp in chosen.groupby("sector"):
        q = tab[tab.sector == sec]
        q = q[abs(q.t - 2561.2739) > 0.25] if sid == A else q
        # Preserve spacings between cycles and their count within each sector.
        v = []
        for delta in np.linspace(-P / 2, P / 2, 601, endpoint=False):
            if abs(delta) < 2 * h:
                continue
            times = grp.tc.values + delta
            if min(times) < q.t.min() or max(times) > q.t.max():
                continue
            mock = [local(q, a, h) for a in times]
            if np.isfinite(mock).all():
                v.append(mock)
        if not v:
            raise ValueError(sec)
        null.append(np.asarray(v)[rng.integers(len(v), size=50000)])
    a = np.median(np.concatenate(null, axis=1), axis=1)
    obs = chosen.ppm.median()
    return {
        "source_id": sid,
        "gaia_visits": d.ng,
        "g_hits": sum(abs(dt) < h / 2),
        "nearest_hours": dt[j] * 24,
        "nearest_z": d.y[j],
        "n_event": len(chosen),
        "med_ppm": obs,
        "wrong_phase_p": (1 + sum(a >= obs)) / (len(a) + 1),
        "wrong_phase_99": np.quantile(a, 0.99),
    }


if __name__ == "__main__":
    a = []
    for sid, p, t, h, file in [
        (A, 10.2985747, 3271.875553, 2.0, "second_ap5"),
        (B, 16.618589, 3679.654413, 3.35, "ap5"),
    ]:
        tab = pd.read_csv(Path(sys.argv[1]) / (file + ".csv.gz"))
        a.append(
            test(sid, p, t, h, tab, pd.read_csv(base / "results/reported_events.csv"))
        )
    df = pd.DataFrame(a)
    df.to_csv(base / "results/fixed_phase.csv", index=False)
    print(df.to_string(index=False))
