"""Split-ensemble proposals for the five systems, conditional on the stated architectures."""
import argparse
from five_model import ADDED, NIGHTLY
import json
from pathlib import Path
import time
import numpy as np
from five_model import HD, MODES, TAU, INPUT, System, derive, HOST
from search import center_on, scale, polish


def nearby(s, start):
    """Precondition a Metropolis proposal with local curvature of whitened residuals."""
    d = scale(s)
    step = 1.0e-5 * d
    v = np.diag(step)
    t = start.copy()
    if s.binary:
        t[-1] = np.clip(t[-1], -0.9999, 0.9999)

    def residual(q):
        p = s.decode(q[None, :])[0][0]
        r = s.independent(p)[1]
        return np.concatenate([y[0] for y in r])

    D = np.array([(residual(t + e) - residual(t - e)) / (2 * h) for e, h in zip(v, step)])
    # Forecast orientation and amplitude degeneracies are regularized for proposals only.
    return np.linalg.cholesky(np.linalg.inv(D @ D.T + np.diag(1.0 / d ** 2)))


def initialize(s, rng, start, n, L):
    chunks = []
    y0 = s.density(start[None, :])[0]
    if not np.isfinite(y0):
        raise ArithmeticError("Invalid seed")
    for attempt in range(30):
        x = start + (rng.normal(size=(n * 3, s.n)) @ L.T) * rng.uniform(0.07, 0.9, size=(n * 3, 1))
        y = s.density(x)
        chunks.extend(x[y > y0 - 50.0])
        if len(chunks) >= n:
            return np.array(chunks[:n])
    raise ArithmeticError("Cannot initialize ensemble")


def choose_blocks(s, b):
    mask = np.ones((len(b), s.n), bool)
    mask[b < 0.18, : s.k] = False
    mask[(b >= 0.18) & (b < 0.42), 7 : s.k + 1 + s.nrv] = False
    if s.count == 2:
        m = (b >= 0.42) & (b < 0.62)
        mask[m, :7] = False
        mask[m, 14:] = False
    return mask


def kernel(s, start, seed, walkers, burn, steps, thin):
    if steps % thin or walkers % 2 or walkers < 2 * (s.n + 1):
        raise ValueError("Sampler settings")
    rng = np.random.default_rng(seed)
    L = nearby(s, start)
    x = initialize(s, rng, start, walkers, L)
    y = s.density(x)
    chain = np.empty((steps // thin, walkers, s.n + 1))
    k = walkers // 2
    ids = np.arange(walkers)
    eps = 0.0004 * scale(s)
    total = np.zeros(2)
    accept = np.zeros(2)
    for it in range(-burn, steps):
        rng.shuffle(ids)
        for half in [0, 1]:
            a = ids[half::2]
            others = x[ids[1 - half :: 2]]
            i = rng.integers(k, size=k)
            j = (i + rng.integers(1, k, size=k)) % k
            delta = others[i] - others[j]
            delta[:, s.angles] = (delta[:, s.angles] + np.pi) % TAU - np.pi
            local = rng.random(k) < 0.18
            delta[local] = np.sqrt(2.0) * (rng.normal(size=(local.sum(), s.n)) @ L.T)
            u = choose_blocks(s, rng.random(k))
            st = 2.38 / np.sqrt(2.0 * u.sum(1))
            a0 = rng.random(k)
            st[a0 < 0.085] = 1.0
            st[(a0 >= 0.085) & (a0 < 0.32)] *= 0.44
            z = x[a] + u * (delta * st[:, None] + eps * rng.normal(size=(k, s.n)))
            center_on(z, start, s.angles)
            trial = s.density(z)
            win = np.log(rng.random(k)) < trial - y[a]
            take = a[win]
            x[take] = z[win]
            y[take] = trial[win]
            total[int(it >= 0)] += k
            accept[int(it >= 0)] += win.sum()
        if it >= 0 and (it + 1) % thin == 0:
            chain[it // thin, :, :-1] = x
            chain[it // thin, :, -1] = y
    return chain, accept / total


def run(args):
    now = time.monotonic()
    args.out.mkdir(exist_ok=True, parents=True)
    modes = json.loads(args.search.read_text())
    for tag in args.modes:
        for hd in args.hd:
            if tag in ("no_binary", "slow_binary", "fast_binary") and hd != 142:
                continue
            if tag == "gaps" and hd != 72659:
                continue
            if tag == "nightly" and hd not in NIGHTLY:
                continue
            if tag == "no_short" and hd not in (142, 204313):
                continue
            candidates = sorted(
                [
                    r
                    for r in modes
                    if r["hd"] == hd and not r["null"] and r["mode"] in (tag, "joint")
                ],
                key=lambda t: -t["l"],
            )
            s = System(hd, args.lib, **MODES[tag])
            good = [r for r in candidates if r["l"] > candidates[0]["l"] - args.window]
            if not good:
                raise ValueError("No starting modes")
            for ix in range(args.offset, args.offset + args.reps):
                path = args.out / f"{tag}_{hd}_{ix}.npz"
                if path.exists():
                    raise FileExistsError(path)
                r = good[ix % len(good)]
                start = np.array(r["x"])
                if r["mode"] != tag:
                    if tag == "no_binary":
                        start = start[:-1]
                    if tag == "slow_binary":
                        # Retain the same physical separation when the binding limit changes.
                        from five_model import stellar_pair

                        start[-1] *= stellar_pair()[0][-1, 2] / s.los[-1]
                    start = polish(s, start)
                seed = [2026122421, hd, list(MODES).index(tag), ix]
                ch, rate = kernel(s, start, seed, args.walkers, args.burn, args.steps, args.thin)
                tmp = path.with_suffix(".tmp.npz")
                np.savez(
                    tmp,
                    chain=ch,
                    start=start,
                    seed=seed,
                    accept=rate,
                    settings=[args.walkers, args.burn, args.steps, args.thin],
                    index=r["index"],
                )
                tmp.replace(path)
                p, v = s.decode(ch[:, :, :-1].reshape(-1, s.n))
                a = derive(p, np.full(len(p), HOST[hd][0]))
                print(
                    tag,
                    hd,
                    ix,
                    "accept",
                    rate.round(3),
                    "max",
                    round(ch[:, :, -1].max(), 3),
                    "elapsed",
                    round(time.monotonic() - now, 1),
                    "P,e,m,i",
                    np.round(
                        np.percentile(
                            np.array([a["period_yr"], p[:, 1], a["mj"], a["inclination"]]),
                            [16, 50, 84],
                            axis=1,
                        ),
                        4,
                    ),
                    flush=True,
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--search", type=Path, default=INPUT / "modes5.json")
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--hd", type=int, choices=HD + ADDED, nargs="+", default=HD)
    p.add_argument("--modes", choices=MODES, nargs="+", default=["joint"])
    for k, v in dict(reps=2, offset=0, walkers=56, burn=1450, steps=3840, thin=8).items():
        p.add_argument("--" + k, type=int, default=v)
    p.add_argument("--window", type=float, default=4.0)
    run(p.parse_args())
