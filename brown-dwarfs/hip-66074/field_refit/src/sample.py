"""Adaptive sequential Monte Carlo over all four bodies.

The pilot analytically collapses a tangent linearization. A final change
of measure uses the complete nonlinear model, and redraws all 11 position,
motion, color and parallax variables. The output has nonuniform weights.
"""
from pathlib import Path
import argparse, sys, time, json, os
import numpy as np
from scipy.special import logsumexp
from model import PN, OUT
from priors import Posterior, BAD
from measurements import O, save, P


def weights(log):
    a = logsumexp(log)
    w = np.exp(log - a)
    return a - np.log(len(w)), w, 1.0 / (w @ w)


def resample(rng, w, n=None):
    if n is None:
        n = len(w)
    j = rng.permutation(len(w))
    c = np.cumsum(w[j])
    c /= c[-1]
    v = np.searchsorted(c, (np.arange(n) + rng.random()) / n)
    return rng.permutation(j[v])


def step_size(b, ll, target):
    lo = b
    hi = 1.0
    v = ll - ll.max()
    if weights((hi - lo) * v)[2] >= target:
        return hi
    for _ in range(38):
        p = (lo + hi) / 2
        if weights((p - b) * v)[2] < target:
            hi = p
        else:
            lo = p
    return hi


def propose(rng, active, donors, post, temp):
    """Metropolis mutations with donors from the frozen half-ensemble.
    Every increment is symmetric conditional on those donors. Wrap unit
    cube values rather than independently clipping correlated components.
    """
    n, d = active.shape
    y = active.copy()
    a = rng.integers(len(donors), size=n)
    b = (a + rng.integers(1, len(donors), size=n)) % len(donors)
    delta = donors[a] - donors[b]
    delta[:, post.periodic] = (delta[:, post.periodic] + 0.5) % 1.0 - 0.5
    idx = post.active
    g = post.groups
    # Use random blocks per row, and a mixture of single-site, joint,
    # prior-redraw, and differential-evolution moves.
    mask = np.zeros((n, d), bool)
    kind = rng.random(n)
    group = rng.integers(len(g), size=n)
    mask[np.ix_(kind < 0.17, idx)] = True
    solo = (kind >= 0.17) & (kind < 0.38)
    mask[np.arange(n)[solo], rng.choice(idx, np.sum(solo))] = True
    for k, j in enumerate(g):
        mask[np.ix_((kind >= 0.38) & (group == k), j)] = True
    nr = mask.sum(1)
    assert np.min(nr) > 0
    v = rng.random(n)
    sc = (1.6 + rng.random(n) * 1.2) / np.sqrt(2 * nr)
    sc[v < 0.10] = 1.0
    sc[(v >= 0.10) & (v < 0.32)] *= 0.34
    shift = delta * sc[:, None] + rng.normal(size=(n, d)) * 0.00023
    uniform = v > 0.88
    shift[uniform] = rng.random((sum(uniform), d))
    rw = (v > 0.72) & (v <= 0.88)
    shift[rw] = rng.normal(size=(np.sum(rw), d)) * 10.0 ** rng.uniform(-3.0, -0.55, (sum(rw), 1))
    y[mask] = (y[mask] + shift[mask]) % 1.0
    if post.s == "g" and post.nb:
        flip = rng.random(n) < 0.10
        y[np.ix_(flip, [21, 23])] = (y[np.ix_(flip, [21, 23])] + 0.5) % 1.0
    return y


def mutate(rng, x, ll, post, t, sweeps):
    m = len(x)
    accept = 0
    for step in range(sweeps):
        a, b = np.split(rng.permutation(m), 2)
        for get, give in ((a, b), (b, a)):
            y = propose(rng, x[get], x[give], post, t)
            h = post.log(y)
            use = (np.log(rng.random(len(a))) < t * (h - ll[get])) & (h > BAD / 2)
            x[get[use]] = y[use]
            ll[get[use]] = h[use]
            accept += use.sum()
    return accept / (m * sweeps)


def quant(a, w, p=[0.05, 0.16, 0.50, 0.84, 0.95]):
    # Conditional draws can have equal orbital masses but different
    # likelihood weights. Preserve input row order at ties for replay.
    k = np.argsort(a, kind="stable")
    y = w[k]
    j = y > 0.0
    y = y[j]
    x = a[k][j]
    y /= y.sum()
    return np.interp(p, y.cumsum() - 0.5 * y, x)


def minutes(t0):
    return round((time.perf_counter() - t0) / 60.0, 3)


def run(name, seed, n=1024, sweeps=14, reps=4, eff=0.64, **kw):
    assert n % 2 == 0 and 0.2 < eff < 0.98
    start = time.perf_counter()
    rng = np.random.default_rng(seed)
    path = O / name
    path.mkdir(exist_ok=True, parents=True)
    print(name, seed, n, sweeps, reps, eff, kw, flush=True)
    post = Posterior(**kw)
    x = rng.random((n, post.ndim))
    ll = post.log(x)
    okay = ll > BAD / 2
    logz = np.log(np.mean(okay))
    assert okay.mean() > 0.5
    if not okay.all():
        more = np.where(~okay)[0]
        for _ in range(16):
            z = rng.random((len(more), post.ndim))
            score = post.log(z)
            ok = score > BAD / 2
            x[more[ok]] = z[ok]
            ll[more[ok]] = score[ok]
            more = more[~ok]
            if not len(more):
                break
        assert np.min(ll) > BAD / 2
    t = 0.0
    logs = []
    roots = np.arange(n)
    for i in range(130):
        b = step_size(t, ll, n * eff)
        lz, w, ess = weights((b - t) * ll)
        logz += lz
        j = resample(rng, w)
        x = x[j].copy()
        ll = ll[j].copy()
        roots = roots[j].copy()
        moves = sweeps + (sweeps if b == 1 else 0)
        acc = mutate(rng, x, ll, post, b, moves)
        p, _ = post.convert(x)
        r = dict(
            stage=i + 1,
            t=b,
            relative_ess=ess / n,
            distinct=len(np.unique(j)),
            lineages=len(np.unique(roots)),
            logZ=logz,
            ll50=np.median(ll),
            llmax=max(ll),
            accept=acc,
            PB50=np.median(p[:, 12]),
            K_or_mass_B50=np.median(p[:, 18]),
            cal50=np.median(p[:, 27]),
            time_min=minutes(start),
        )
        logs.append(r)
        print(
            "%2d t %.6g  logZ %9.2f  ll %9.2f best %8.2f acc %.3f roots %d  P %.2f  ampl %.2f  %.2f min"
            % (
                i + 1,
                b,
                logz,
                r["ll50"],
                r["llmax"],
                acc,
                r["lineages"],
                r["PB50"],
                r["K_or_mass_B50"],
                r["time_min"],
            ),
            flush=True,
        )
        t = b
        if b == 1.0:
            break
    assert t == 1.0
    save(path / f"stages_{seed}.csv", logs)
    repeat = np.repeat(x, reps, axis=0)
    zseed = int(rng.integers(2 ** 60))
    normal = np.random.default_rng(zseed).normal(size=(n * reps, 11))
    ld, p, aux = post.exact(repeat, normal)
    delta = ld - np.repeat(ll, reps)
    assert max(delta) > -1.0e6
    corr, w, ess = weights(delta)
    wp = w.reshape(n, reps).sum(1)
    info = dict(
        name=name,
        seed=seed,
        n=n,
        sweeps=sweeps,
        reps=reps,
        eff=eff,
        stages=len(logs),
        start_fraction=float(okay.mean()),
        options=kw,
        logZ_pilot=logz,
        correction=corr,
        logZ=logz + corr,
        weighted_ess=ess,
        particles_ess=1.0 / (wp @ wp),
        heaviest=wp.max(),
        allowed=float(np.mean(delta > BAD / 2)),
        time_min=minutes(start),
    )
    print(info, flush=True)
    # Keep a sufficient record to reproduce every exact draw and reweight.
    # Never expose a truncated run to the resume logic. The temporary
    # name also falls outside the posterior_*.npz input pattern.
    pending = path / f"building_{seed}.npz"
    np.savez_compressed(
        pending,
        u=x,
        zseed=zseed,
        logpilot=ll,
        logexact=ld,
        weights=w,
        roots=roots,
        info=json.dumps(info),
    )
    summary = []
    for key, row in zip(PN + OUT, list(p.T) + list(aux.T)):
        vals = quant(row, w)
        summary.append(dict(quantity=key, **dict(zip(["q05", "q16", "q50", "q84", "q95"], vals))))
        if key in [
            "ma",
            "mb",
            "PB",
            "eB",
            "KA",
            "KB",
            "photoA",
            "photoB",
            "m2A",
            "m2B",
            "aw",
            "ew",
            "plxA",
            "kp_pred",
            "grid",
        ]:
            print(key, np.round(vals, 5))
    save(path / f"summary_{seed}.csv", summary)
    pending.replace(path / f"posterior_{seed}.npz")
    return info


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("name")
    a.add_argument("s", choices=["c", "g"])
    a.add_argument("--seeds", default="19")
    for k, v in dict(
        n=1024,
        sweeps=14,
        reps=4,
        threads=4,
        eff=0.64,
        kpic=500.0,
        width=0.7,
        bp=0.35,
        jmax=200.0,
        incl="isotropic",
        kpm="contrast",
        bprior="K",
        masscap=999.0,
        common_nights=0,
        velocity="published",
        sky="base",
        bridge="none",
        inner="AB",
        light="free",
        bsearch="wide",
    ).items():
        a.add_argument("--" + k, type=type(v), default=v)
    d = vars(a.parse_args())
    seeds = list(map(int, d.pop("seeds").split(",")))
    for seed in seeds:
        run(seed=seed, **d)
