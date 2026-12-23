"""Test the compiled likelihood against independent orbital and finite-exposure integrals."""

import sys

import numpy as np
import pandas as pd

from fit import Joint
from transit import extract, out, root, targets

sys.path.insert(0, str(root / "astrometry"))
from compare_gaia import components


def test(st):
    fit = Joint(st)
    A = st == "A"
    xx = fit.init.copy()
    o = fit.model(xx[None, :])[0]
    p, t, h, k, ci, Omega, K, M, _R, *_ = xx
    w = np.arctan2(k, h)
    e = np.hypot(h, k)
    Om = np.deg2rad(Omega)
    np.testing.assert_allclose(
        o[7] ** 3 / (M + o[7]) ** 2,
        (p * 86400 * K**3 * 1e9 * (1 - e**2) ** 1.5)
        / (2 * np.pi * 1.3271244e20 * (1 - ci**2) ** 1.5),
        rtol=2e-6,
    )

    def proj(t):
        return components(t, p, e, w, o[16])

    t, s, c, dt, pf, Y, E = fit.ast.T
    u, v, _ = proj(t)
    z = np.hypot(E, xx[9])
    ells = []
    for sign in (1, -1):
        orb = (o[19] - xx[12] * o[8]) * (
            (s * np.sin(Om) + c * np.cos(Om)) * u
            + sign * ci * (s * np.cos(Om) - c * np.sin(Om)) * v
        )
        L = np.c_[s, c, s * dt, c * dt, pf + orb] / z[:, None]
        r = Y / z - L @ np.linalg.lstsq(L, Y / z, rcond=None)[0]
        ells.append(-np.log(z).sum() - 0.5 * (r @ r + np.linalg.slogdet(L.T @ L)[1]))
    assert abs(o[0] - (np.logaddexp(*ells) - np.log(2))) < 2e-5
    t, y, err, g = fit.rv.T
    delay = o[19] * np.sqrt(1 - ci**2) * proj(t)[1] * 499.00478 / 86400
    vel = K * proj(t - delay * (g > 0))[2]
    weights = 1 / (err**2 + np.where(g, xx[10], 0.8) ** 2)
    for j in np.unique(g).astype(int):
        use = g == j
        assert abs(np.average((y - vel)[use], weights=weights[use]) - o[4 + j]) < 1e-5
    D = H = 0
    for s0 in extract(st)[0]:
        if s0["side"]:
            continue
        u = s0["t"] + s0["center"] - o[9] - p * s0["cycle"]
        times = u[:, None] + s0["w"][:, None] * ((np.arange(4096) + 0.5) / 4096 - 0.5)
        mu = 1 - o[11] ** 2 - (times / o[13]) ** 2
        y = s0["dil"] * np.mean(
            (1 - xx[13] + xx[13] * np.sqrt(np.maximum(0.0, mu))) * (mu > 0), axis=1
        )
        D += y @ s0["W"] @ s0["y"]
        H += y @ s0["W"] @ y
    np.testing.assert_allclose(o[21:23], [D, H], rtol=0.0003)
    d = pd.read_csv(out / f"posterior_{st}1.csv.gz")
    assert len(d) == 1600 and d.b.between(0, 1).all()
    if not A:
        assert "depth_occ" not in d
    print(st, "AL marginalization, RV offsets, mass function and exposure integral OK")


if __name__ == "__main__":
    for st in targets:
        test(st)
    e = pd.read_csv(out / "conjunctions.csv")
    assert not e.duplicated(["tic", "cycle"]).any() and len(e) == 57
    assert (e[e.tic == 52869343].high_minutes == 0).all()
    assert e.priority.eq("full").sum() == 2 and e.priority.eq("pulse_only").sum() == 3
    t = pd.read_csv(out / "sectors.csv")
    assert t.n_all.sum() == 81542 and len(t) == 14
    q = pd.read_csv(out / "diagnostics.csv")
    assert q.max_ensemble_split_R.max() < 1.02 and q.min_ess.min() > 500
    print("Coverage, chains, schedule OK")
