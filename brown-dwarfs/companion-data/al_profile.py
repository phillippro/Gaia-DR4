"""Kepler alternatives, fixed-mass caps and dates omitted from AL 189 B."""
import sys

import numpy as np
from scipy.optimize import minimize

from aljoint import MASS, MJ, PLX, Fit
from inventory import save
from orbits import alpha


def moments(f):
    start = 1 / 2000.0
    end = 1 / 300.0
    freq = np.linspace(start, end, int(np.ceil(np.ptp(f.t) * (end - start) * 14)) + 1)
    trial = [(1 / k, 0.0, 0.0) for k in freq]
    for e, n in [(0.2, 8), (0.4, 12), (0.6, 16), (0.8, 24)]:
        trial.extend((1 / k, e, j / n) for k in freq for j in range(n))
    pars = np.asarray(trial)
    moments = []
    base = []
    for j in range(0, len(pars), 256):
        p, e, ph = pars[j : j + 256].T
        W = f.R @ f.basis(p[:, None], e[:, None], ph[:, None])
        moments.append(W.transpose(0, 2, 1) @ W)
        base.append(W.transpose(0, 2, 1) @ f.r)
    H = np.concatenate(moments)
    g = np.concatenate(base)
    return pars, H, g


def quick(H, g, c, cap):
    # Exact projection of 2x2 matrices onto the spectral-norm ball.
    # alpha = norm(prograde part) + norm(retrograde part).
    v = np.linalg.eigvalsh(H)
    L = v[:, -1]
    momentum = (np.sqrt(L) - np.sqrt(v[:, 0])) / (np.sqrt(L) + np.sqrt(v[:, 0]))
    x = c.copy()
    prev = x
    for j in range(120):
        y = x - ((H @ x[:, :, None])[:, :, 0] - g) / L[:, None]
        a, b, u, d = y.T
        p = 0.5 * (a + d)
        q = 0.5 * (u - b)
        r = 0.5 * (a - d)
        s = 0.5 * (u + b)
        m = np.hypot(p, q)
        n = np.hypot(r, s)
        # Project (m,n) onto the nonnegative l1 ball.
        mp = np.where(m + n <= cap, m, np.clip((cap + m - n) * 0.5, 0.0, cap))
        np_ = np.where(m + n <= cap, n, cap - mp)
        P = mp / np.maximum(m, 1e-16)
        R = np_ / np.maximum(n, 1e-16)
        f = np.column_stack([P * p + R * r, R * s - P * q, P * q + R * s, P * p - R * r])
        if np.max(np.abs(f - prev)) < 1.0e-6:
            break
        x = f + momentum[:, None] * (f - prev)
        prev = f
    return f


def optimize(f, scenarios, maxe=0.8):
    pars, H, g = moments(f)
    c = np.linalg.solve(H, g[:, :, None])[:, :, 0]
    rows = []
    for mass in scenarios:
        capfun = lambda p: alpha(p, 13.0, mass, PLX) if mass else None
        z = quick(H, g, c, capfun(pars[:, 0])) if mass else c
        gains = np.sum(z * (2 * g - (H @ z[:, :, None])[:, :, 0]), axis=1)
        i = np.argmax(gains)
        # Validate that the actual scalar constrained solution agrees with the
        # fast grid screening at the selected maximum.
        control = f.fit(*pars[i], cap=capfun(pars[i, 0]))[0]
        assert abs(control["gain"] - gains[i]) < 2.0e-4, (control, gains[i])
        for ecc in [False, True]:
            use = np.flatnonzero((pars[:, 1] <= maxe) if ecc else (pars[:, 1] == 0.0))
            seen = []
            best = None
            for k in use[np.argsort(gains[use])[::-1]]:
                p, e, ph = pars[k]
                if any(
                    abs(1 / p - 1 / a) < 0.5 / np.ptp(f.t) and abs(e - b) < 0.32 for a, b in seen
                ):
                    continue
                seen.append((p, e))

                def point(x):
                    per = np.exp(x[0])
                    return f.fit(
                        per, x[1] if ecc else 0.0, x[2] % 1 if ecc else 0.0, cap=capfun(per)
                    )[0]

                x0 = [np.log(p), e, ph] if ecc else [np.log(p)]
                bounds = [(np.log(300.0), np.log(2000.0))]
                if ecc:
                    bounds += [(0.0, maxe), (ph - 0.5, ph + 0.5)]
                res = minimize(
                    lambda x: point(x)["chi"],
                    x0,
                    bounds=bounds,
                    method="L-BFGS-B",
                    options={"maxiter": 120, "ftol": 1.0e-11},
                )
                val = point(res.x)
                if best is None or val["chi"] < best["chi"]:
                    best = dict(**val, grid_peak=gains[k], success=res.success)
                if len(seen) >= (5 if ecc else 2):
                    break
            rows.append(
                dict(
                    limit="13 MJ" if mass else "free",
                    assumed_host_mj=mass,
                    shape="eccentric" if ecc else "circular",
                    **best
                )
            )
    return rows


def orbitcheck():
    args = [
        ("standard", {}),
        ("rescaled", dict(gaia_err="null", rho=0.5)),
        ("alt IR", dict(err="constant", profile="gauss")),
        ("Gaia only", dict(sample="sky")),
        ("scan", dict(nuisance="scan")),
    ]
    out = []
    for key, arg in args:
        f = Fit(**arg)
        cases = [0.0, MASS]
        if key in ("standard", "rescaled"):
            cases += [0.06 * MJ, 50.0]
        rows = optimize(f, cases)
        for r in rows:
            free = next(x for x in rows if x["limit"] == "free" and x["shape"] == r["shape"])
            print(
                key,
                r["shape"],
                round(r["assumed_host_mj"], 2),
                *[
                    round(r[k], 3)
                    for k in ["period_d", "ecc", "phase", "axis_mas", "dark_mj", "gain"]
                ],
                round(r["chi"] - free["chi"], 2),
                flush=True
            )
            out.append(dict(scenario=key, **r, cap_penalty=r["chi"] - free["chi"]))
        save("results/al_kepler.csv", out)


def remove():
    f = Fit()
    out = []
    for j in range(f.g.max() + 1):
        a = f.g == j
        tag = f.part[a][0]
        t = f.t[a].mean()
        ff = Fit(drop=j)
        p = ff.peak()
        out.append(dict(removed=j, stream=tag, omitted_t=t, omitted_n=sum(a), **p))
    save("results/al_blocks.csv", out)


if __name__ == "__main__":
    if "--delete" in sys.argv:
        remove()
    else:
        orbitcheck()
