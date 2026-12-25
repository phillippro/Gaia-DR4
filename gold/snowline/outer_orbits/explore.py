"""Search the local orbital families from multiple starting populations."""
import argparse
import json
from pathlib import Path
import time
import numpy as np
from kepler_fit import Target, physical, transform, HD, TAU, TP0, TINNER, DAYS


def spread(t):
    # Marginal scales in transformed variables for local proposals only.
    if t.hd == 33636:
        s = [0.008, 0.006, 0.011, 3.0, 0.008, 0.08, 0.1]
    elif t.hd == 68988:
        s = [0.16, 0.17, 0.08, 70.0, 0.08, 0.2, 0.35]
    else:
        s = [0.23, 0.24, 0.15, 180.0, 0.18, 0.16, 0.3]
    s += [0.45, 0.42, 0.42, 0.65]
    if t.inner:
        s += [1.5e-6, 0.004, 0.030, 0.030, 0.005]
    return np.array(s)


def initial(t, rng, size, wide=False):
    x = t.start + rng.normal(size=(size, t.n)) * spread(t)
    x[:, :5] = t.start[:5] + (x[:, :5] - t.start[:5]) * rng.uniform(0.0, 1.0, (size, 1))
    if t.hd == 33636:
        x[:, 0] = t.start[0] + 1.5 * (x[:, 1] - t.start[1]) + rng.normal(size=size) * 0.001
    if wide and t.hd != 33636:
        x[:, 0] = rng.uniform(6.0, 10.0, size)
        x[:, 1] = rng.uniform(-3.0, -0.07, size)
        x[:, 3] = TP0[t.hd] + rng.normal(size=size) * 2500.0
        x[:, 2] = rng.uniform(-np.pi, np.pi, size) + t.start[2]
        x[:, 4] = rng.uniform(4.0, 6.2, size)
        x[:, 7:11] += 1.0
    x[:, 5] = rng.uniform(-0.997, 0.997, size)
    x[:, 6] = rng.uniform(-np.pi, np.pi, size)
    return x


def wrap(x, i, centre):
    x[:, i] = centre + (x[:, i] - centre + np.pi) % TAU - np.pi


def optimize(t, seed, side=0, size=100, steps=260, wide=False):
    rng = np.random.default_rng([seed, t.hd])
    v = initial(t, rng, 32 * size, wide)
    if side:
        v[:, 5] = abs(v[:, 5]) * side
    l = t.density(v)
    o = np.argsort(-l)[:size]
    x, y = v[o], l[o]
    if not np.isfinite(y).all():
        raise RuntimeError("Not enough finite seeds")
    for k in range(steps):
        for j in [2, 6] + ([13] if t.inner else []):
            wrap(x, j, x[np.argmax(y), j])
        a, b, c = rng.integers(size, size=(3, size))
        top = x[np.argsort(-y)[: max(4, size // 4)]]
        base = np.where(rng.random((size, 1)) < 0.6, x[a], top[rng.integers(len(top), size=size)])
        u = base + rng.uniform(0.45, 0.87, size=(size, 1)) * (x[b] - x[c])
        u += rng.normal(size=x.shape) * spread(t) * 0.005
        mask = rng.random(u.shape) < rng.uniform(0.25, 1.0, size=(size, 1))
        u = np.where(mask, u, x)
        if side:
            u[:, 5] = side * abs(u[:, 5])
        z = t.density(u)
        move = z > y
        x[move] = u[move]
        y[move] = z[move]
    v = x[y.argmax()].copy()
    for j in [2, 6] + ([13] if t.inner else []):
        v[j] = (v[j] - t.start[j] + np.pi) % TAU - np.pi + t.start[j]
    return v, y.max()


def explore(args):
    records = []
    t0 = time.monotonic()
    for k in args.hd:
        t = Target(k, args.lib, mode=args.mode, hires=args.hires)
        for ix, side in enumerate((0, -1, 1, 0)):
            wide = ix == 3 and k != 33636
            x, l = optimize(t, 302163 + ix, side, steps=480 if wide else 270, wide=wide)
            p = physical(x[None, :])[0]
            q, d = t.independent(p)
            print(
                k,
                side,
                wide,
                round(l, 2),
                p[:11].round(4),
                q[:4].round(2),
                [round(max(abs(u[0])), 3) for u in d],
                round(time.monotonic() - t0, 2),
                flush=True,
            )
            records.append(dict(hd=k, side=side, wide=wide, x=x.tolist(), l=l))
            args.out.write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hd", nargs="+", type=int, choices=HD, default=list(HD))
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--mode", choices=["joint", "gaia", "rv"], default="joint")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--hires", choices=["early", "full", "raw"])
    explore(p.parse_args())
