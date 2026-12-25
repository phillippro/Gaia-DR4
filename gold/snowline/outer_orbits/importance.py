"""Check sampler tails by direct importance integration with held-out proposals."""
import argparse
from pathlib import Path
import time

import numpy as np
from scipy.special import logsumexp, gammaln
from scipy.stats import genpareto

from kepler_fit import HD, INPUT, OUT, Target, physical, TAU
from posterior import read, derive, write, quant, membership
from sample import MODES


def em(x, k, rng, steps=32):
    """Fit a full covariance mixture to a subset of the pilot. Work in whitened space."""
    n, d = x.shape
    mean = x.mean(0)
    base = np.linalg.cholesky(np.cov(x.T))
    q = np.linalg.solve(base, (x - mean).T).T
    # Start with centres separated in whitened space, one per cluster.
    m = [q[rng.integers(n)]]
    r = np.full(n, np.inf)
    for _ in range(k - 1):
        r = np.minimum(r, np.sum((q - m[-1]) ** 2, axis=1))
        m.append(q[rng.choice(n, p=r / r.sum())])
    m = np.array(m)
    p = np.ones(k) / k
    c = np.eye(d)[None, :, :].repeat(k, axis=0)
    score = np.empty((k, n))
    for _ in range(steps):
        for j in range(k):
            L = np.linalg.cholesky(c[j])
            v = (q - m[j]) @ np.linalg.inv(L).T
            score[j] = np.log(p[j]) - np.log(L.diagonal()).sum() - 0.5 * np.einsum("ij,ij->i", v, v)
        t = np.exp(score - logsumexp(score, axis=0))
        # A small component can otherwise collapse onto repeated pilot states.
        t += 0.25 / n
        mass = t.sum(axis=1)
        p = mass / mass.sum()
        m = (t @ q) / mass[:, None]
        for j in range(k):
            z = q - m[j]
            c[j] = ((z.T * t[j]) @ z) / mass[j] + np.eye(d) * 0.0003
    return p, m @ base.T + mean, base @ np.linalg.cholesky(c)


def mixture_draw(mix, n, rng):
    # Heavy tails around the fitted means reduce dependence on the pilot.
    p, m, L = mix
    d = m.shape[1]
    dof = 12.0
    i = rng.choice(len(p), size=n, p=p)
    z = rng.standard_normal((n, d)) * np.sqrt(dof / rng.chisquare(dof, size=(n, 1)))
    x = np.empty_like(z)
    for j in range(len(p)):
        u = i == j
        x[u] = m[j] + z[u] @ L[j].T
    a = gammaln((dof + d) * 0.5) - gammaln(dof * 0.5) - 0.5 * d * np.log(dof * np.pi)
    logq = np.full(n, -np.inf)
    for j in range(len(p)):
        u = (x - m[j]) @ np.linalg.inv(L[j]).T
        r = np.einsum("ij,ij->i", u, u)
        loc = a + np.log(p[j]) - np.log(L[j].diagonal()).sum()
        logq = np.logaddexp(logq, loc - 0.5 * (d + dof) * np.log1p(r / dof))
    return x, logq


def make_proposal(t, x, seed, k):
    rng = np.random.default_rng(seed)
    p = x[:, :, :-1].reshape(-1, t.n).copy()
    for j in [2, 6] + ([13] if t.inner else []):
        centre = np.angle(np.exp(1j * p[:, j]).mean())
        p[:, j] = centre + (p[:, j] - centre + np.pi) % TAU - np.pi
    m = p.mean(axis=0)
    ix = rng.choice(len(p), size=min(12288, len(p)), replace=False)
    return m, em(p[ix], k, rng)


def one_check(t, tag, ix, settings, n):
    centre, mix = settings
    key = [2026122411, t.hd, list(MODES).index(tag), ix]
    rng = np.random.default_rng(key)
    x, logq = mixture_draw(mix, n, rng)
    ok = np.ones(len(x), bool)
    for j in [2, 6] + ([13] if t.inner else []):
        ok &= abs(x[:, j] - centre[j]) < np.pi
    z = x[ok]
    with np.errstate(over="ignore", under="ignore"):
        val = t.density(z)
    logw = val - logq[ok]
    keep = np.isfinite(logw)
    p = physical(z[keep])
    logw = logw[keep]
    const = logsumexp(logw)
    w = np.exp(logw - const)
    host = rng.normal(t.h.mass_c, t.h.mass_err_c, len(p))
    values = derive(p, host)
    values["e"] = p[:, 1]
    order = np.sort(w)
    # A diagnostic only. Use unsmoothed weights for all integrations.
    m = int(min(0.2 * len(order), 3.0 * np.sqrt(len(order))))
    top = order[-m:] / order[-m - 1] - 1.0
    tail = genpareto.fit(top, floc=0.0)[0]
    result = dict(
        hd=t.hd,
        mode=tag,
        run=ix,
        n=n,
        valid=len(w),
        ess=1.0 / (w @ w),
        max_weight=w.max(),
        shape=tail,
        log_int=const - np.log(n),
        **membership(values, w)
    )
    for name, a in values.items():
        for col, stat in quant(a, w).items():
            result[name + "_" + col] = stat
    return result, p, w


def systematic(w, number, rng):
    ref = (np.arange(number) + rng.uniform()) / number
    starts = w.cumsum()
    starts[-1] = 1.0
    return np.searchsorted(starts, ref)


def compute(folder, modes, stars, out, lib, n=65536, k=12):
    records = []
    now = time.monotonic()
    out.mkdir(parents=True, exist_ok=True)
    for tag in modes:
        for hd in stars:
            if tag.startswith("broad_") and hd != 26161:
                continue
            if tag.endswith("no_activity") and hd != 68988:
                continue
            t = Target(hd, lib, **MODES[tag])
            chains, _ = read(folder, tag, hd)
            data = {}
            for ix, x in enumerate(chains):
                template = make_proposal(t, x, [hd, ix, 2026122409], k)
                row, p, w = one_check(t, tag, ix, template, n)
                rng = np.random.default_rng([2026122412, hd, ix])
                idx = systematic(w, 8192, rng)
                data["s" + str(ix)] = p[rng.permutation(idx)]
                records.append(row)
                print(
                    tag,
                    hd,
                    ix,
                    "ESS max-weight tail lnint e P M",
                    np.round(
                        [
                            row[key]
                            for key in (
                                "ess",
                                "max_weight",
                                "shape",
                                "log_int",
                                "e_p50",
                                "period_yr_p50",
                                "mj_p50",
                            )
                        ],
                        5,
                    ),
                    "elapsed",
                    round(time.monotonic() - now, 1),
                    flush=True,
                )
            np.savez_compressed(out / ("draws_" + tag + "_" + str(hd) + ".npz"), **data)
            write(records, "importance", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=INPUT / "chains")
    p.add_argument("--modes", nargs="+", choices=list(MODES), default=["joint", "early", "updated"])
    p.add_argument("--stars", nargs="+", type=int, choices=HD, default=list(HD))
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--n", type=int, default=65536)
    p.add_argument("--k", type=int, default=12)
    compute(**vars(p.parse_args()))
