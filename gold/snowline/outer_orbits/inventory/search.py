"""Search alternative orbit families within the published period windows."""
import argparse
from five_model import ADDED
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from five_model import HD, MODES, TAU, System, elements

# Rough step scales for exploration in transformed coordinates, not prior widths.
SCALE = {
    142: [0.22, 0.2, 0.2, 0.3, 0.2, 0.7, 1.0, 0.002, 0.15, 0.15, 0.1, 0.1, 0.7, 1.5],
    62364: [0.04, 0.02, 0.02, 0.04, 0.04, 0.5, 1.5],
    72659: [0.44, 0.22, 0.22, 0.4, 0.42, 0.65, 0.75, 0.018, 0.08, 0.08, 0.09, 0.12, 0.6, 1.1],
    156279: [
        0.016,
        0.017,
        0.014,
        0.025,
        0.018,
        0.38,
        0.6,
        0.00008,
        0.002,
        0.001,
        0.002,
        0.002,
        0.45,
        1.5,
    ],
    204313: [0.35, 0.26, 0.26, 0.7, 0.8, 1.0, 1.0, 0.018, 0.09, 0.07, 0.1, 0.08, 0.65, 1.3],
    169830: [
        0.012,
        0.05,
        0.05,
        0.05,
        0.055,
        0.4,
        0.3,
        0.0006,
        0.025,
        0.025,
        0.028,
        0.04,
        0.55,
        0.58,
    ],
    183263: [
        0.012,
        0.041,
        0.05,
        0.04,
        0.04,
        0.34,
        0.36,
        0.0006,
        0.011,
        0.015,
        0.017,
        0.012,
        0.37,
        0.41,
    ],
}


def scale(s):
    return np.array(SCALE[s.hd][-s.k :] + [0.7] + [0.42] * s.nrv + ([0.52] if s.binary else []))


def center_on(v, x, a):
    v[:, a] = x[a] + (v[:, a] - x[a] + np.pi) % TAU - np.pi


def proposed(s, n, rng, ix):
    x = s.start.copy()
    null = s.count == 1 and s.hd != 62364
    if s.hd == 156279 and not null:
        x[5:7] = np.arctanh(np.cos(np.deg2rad(60.8))), np.deg2rad(306.0)
        x[12:14] = np.arctanh(np.cos(np.deg2rad(75.3))), np.deg2rad(301.5)
    if s.hd == 72659 and not null and ix % 2:
        x[:7] = elements(35500.0, 0.114, 133.0, 2463745.0, 74.0, 40.0, 105.0)
    v = x + rng.normal(size=(n, s.n)) * scale(s)
    for offset in range(0, s.k, 7):
        v[:, offset : offset + 5] = x[offset : offset + 5] + (
            v[:, offset : offset + 5] - x[offset : offset + 5]
        ) * rng.uniform(0.05, 1.25, (n, 1))
        idx = rng.random(n) < 0.72
        v[idx, offset + 5] = rng.uniform(-2.0, 2.0, idx.sum())
        v[idx, offset + 6] = rng.uniform(0.0, TAU, idx.sum())
    v[:, s.k] += rng.uniform(0.0, 1.7, n)
    if s.binary:
        v[:, -1] = rng.uniform(-0.995, 0.995, n)
    if ix >= 2 and not null and s.hd in (142, 72659, 204313):
        v[:, 0] = rng.uniform(*np.log(s.bounds[0]), n)
        v[:, 1:3] = rng.uniform(-0.73, 0.73, (n, 2))
        v[:, 3] = rng.uniform(-np.pi, np.pi, n)
        v[:, 4] = rng.uniform(np.log(2.0), np.log(250.0), n)
    if ix in (1, 2):
        v[:, 5] = abs(v[:, 5]) * (1 if ix == 1 else -1)
    return v


def polish(s, x, bound=0):
    # Numerical derivatives in units of each parameter. Finish against the
    # integrated likelihood and the same prior as the posterior samples.
    step = scale(s)
    step[np.arange(s.count) * 7 + 5] *= 0.5
    step[np.arange(s.count) * 7 + 6] *= 0.4
    h = 2.0e-5
    grid = h * np.r_[np.eye(s.n), -np.eye(s.n), np.zeros((1, s.n))]

    def f(v):
        q = x + (v + grid) * step
        y = -s.density(q)
        if bound:
            y[bound * q[:, 5] < 0.0] = np.inf
        if not np.isfinite(y[-1]):
            return 1.0e30, np.zeros(s.n)
        y = np.where(np.isfinite(y), y, y[-1] + 0.001)
        return y[-1], (y[: s.n] - y[s.n : -1]) / (2.0 * h)

    v = minimize(f, np.zeros(s.n), method="BFGS", jac=True, options=dict(maxiter=210, gtol=0.001))
    return x + v.x * step


def optimize(s, ix, n=82, steps=345, seed=202612240):
    rng = np.random.default_rng([s.hd, ix, seed, s.count])
    v = proposed(s, 32 * n, rng, ix)
    y = s.density(v)
    take = np.argsort(-y)[:n]
    x, y = v[take], y[take]
    if not np.isfinite(y).all():
        raise RuntimeError("Bad initial population")
    for step in range(steps):
        center_on(x, x[y.argmax()], s.angles)
        a, b, c = rng.integers(n, size=(3, n))
        top = x[np.argsort(-y)[: n // 5]]
        base = np.where(rng.random((n, 1)) < 0.5, x[a], top[rng.integers(len(top), size=n)])
        d = x[b] - x[c]
        d[:, s.angles] = (d[:, s.angles] + np.pi) % TAU - np.pi
        v = base + rng.uniform(0.36, 0.85, (n, 1)) * d
        v += rng.normal(size=v.shape) * 0.001 * scale(s)
        mask = rng.random(v.shape) < rng.uniform(0.16, 0.99, (n, 1))
        z = np.where(mask, v, x)
        if ix == 1 or ix == 2:
            z[:, 5] = abs(z[:, 5]) * (1.0 if ix == 1 else -1.0)
        l = s.density(z)
        hit = l > y
        y[hit] = l[hit]
        x[hit] = z[hit]
    v = x[y.argmax()]
    side = {1: 1, 2: -1}.get(ix, 0)
    w = polish(s, v, side)
    if s.density(w[None])[0] < y.max():
        w = v
    center_on(w[None], s.start, s.angles)
    return w


def record(s, w, ix, mode, null):
    p, lp = s.decode(w[None, :])
    m = s.evaluate(p)[0]
    val = m[:2].sum() + lp[0]
    _, r = s.independent(p[0])
    d = p[0].copy()
    d[5] = np.rad2deg(np.arccos(d[5]))
    d[6] = np.rad2deg(d[6]) % 360.0
    print(
        s.hd,
        mode,
        int(null),
        ix,
        round(val, 2),
        d[:7].round(3),
        d[14:].round(3),
        m[[0, 1, 14, 16]].round(3),
        [round(max(abs(a[0])), 3) for a in r],
        flush=True,
    )
    return dict(
        hd=s.hd,
        mode=mode,
        null=null,
        index=ix,
        l=val,
        x=w.tolist(),
        p=p[0].tolist(),
        fit=m.tolist(),
    )


def search(a):
    t0 = time.monotonic()
    rows = []
    a.out.parent.mkdir(exist_ok=True, parents=True)
    for tag in a.modes:
        for hd in a.hd:
            if a.null and hd == 62364:
                continue
            if tag == "no_binary" and hd != 142:
                continue
            if tag == "gaps" and hd != 72659:
                continue
            if tag == "no_short" and hd not in (142, 204313):
                continue
            s = System(hd, a.lib, null=a.null, **MODES[tag])
            for k in a.ix:
                w = optimize(s, k)
                rows.append(record(s, w, k, tag, a.null))
                a.out.write_text(json.dumps(rows, indent=1) + "\n")
                print("elapsed", round(time.monotonic() - t0, 2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--hd", type=int, nargs="+", default=HD, choices=HD + ADDED)
    p.add_argument("--ix", type=int, nargs="+", default=[0, 1, 2, 3])
    p.add_argument("--modes", nargs="+", default=["joint"], choices=MODES)
    p.add_argument("--null", action="store_true")
    search(p.parse_args())
