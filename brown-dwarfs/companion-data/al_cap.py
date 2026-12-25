"""Search for lower-mass perturbations with a cap imposed at every frequency.

The sky coefficients of a circular orbit form a 2x2 matrix. The constraint
is a bound on its largest singular value. The dual bound below prunes
frequencies that cannot win. Both the data and null trials use the same
constrained optimization.
"""
import numpy as np
from numba import njit

from al_short import adjust
from aljoint import MASS, PLX, Fit, bounded
from inventory import read, save
from orbits import alpha


@njit
def nuclear(a, b, c, d):
    return np.sqrt(max((a + d) ** 2 + (b - c) ** 2, (a - d) ** 2 + (b + c) ** 2))


@njit
def maximize(grad, factor, H, R, limit, best, ix, offset):
    count = 0
    fail = 0
    for i in range(len(H)):
        g = grad[i]
        v = H[i]
        w = R[i]
        cap = limit[i]
        rate = 1.0 / factor[i, 1]
        for j in range(g.shape[1]):
            a, b, c, d = g[0, j], g[1, j], g[2, j], g[3, j]
            if 2.0 * cap * nuclear(a, b, c, d) <= best[j]:
                continue
            z = w[0, 0] * a
            y = w[1, 0] * a + w[1, 1] * b
            t = w[2, 0] * a + w[2, 1] * b + w[2, 2] * c
            r = w[3, 0] * a + w[3, 1] * b + w[3, 2] * c + w[3, 3] * d
            if z * z + y * y + t * t + r * r <= best[j]:
                continue
            x = 0.0
            u = 0.0
            s = 0.0
            h = 0.0
            gain = 0.0
            for it in range(150):
                A = a - (v[0, 0] * x + v[0, 1] * u + v[0, 2] * s + v[0, 3] * h)
                B = b - (v[1, 0] * x + v[1, 1] * u + v[1, 2] * s + v[1, 3] * h)
                C = c - (v[2, 0] * x + v[2, 1] * u + v[2, 2] * s + v[2, 3] * h)
                D = d - (v[3, 0] * x + v[3, 1] * u + v[3, 2] * s + v[3, 3] * h)
                gdot = A * x + B * u + C * s + D * h
                gain = a * x + b * u + c * s + d * h + gdot
                gap = 2.0 * (cap * nuclear(A, B, C, D) - gdot)
                if gap < 1.0e-5 or gain + gap <= best[j]:
                    break
                xx = x + rate * A
                uu = u + rate * B
                ss = s + rate * C
                hh = h + rate * D
                p = 0.5 * (xx + hh)
                q = 0.5 * (ss - uu)
                m = 0.5 * (xx - hh)
                n = 0.5 * (uu + ss)
                a0 = np.sqrt(p * p + q * q)
                b0 = np.sqrt(m * m + n * n)
                if a0 + b0 <= cap:
                    x, u, s, h = xx, uu, ss, hh
                else:
                    v0 = max(0.0, min(cap, (cap + a0 - b0) * 0.5))
                    P = v0 / max(a0, 1.0e-16)
                    M = (cap - v0) / max(b0, 1.0e-16)
                    x = P * p + M * m
                    u = M * n - P * q
                    s = M * n + P * q
                    h = P * p - M * m
            if gain > best[j]:
                ix[j] = i + offset
                best[j] = gain
            if it >= 149 and gap > 1.0e-3:
                fail += 1
            count += 1
    return count, fail


def run(model, f, slow, seed, ntrial=2047):
    L, y, Q = adjust(f, slow)
    n = len(y)
    rng = np.random.default_rng(seed)
    wild = y[:, None] * rng.choice([-1.0, 1.0], (f.g.max() + 1, ntrial))[f.g]
    Y = np.column_stack([y, wild, rng.normal(size=(n, ntrial))])
    rss = np.sum((Y - Q @ (Q.T @ Y)) ** 2, axis=0)
    # Maximize the actual gain. Renormalizing by RSS comes after applying the
    # angular cap, which is fixed in mas rather than in units of noise.
    grid = np.linspace(1.0, 1 / 300.0, int(np.ceil(6.0 * np.ptp(f.t) * (1.0 - 1.0 / 300.0))) + 1)
    bounds = [60.0, 300.0]
    out = []
    best = np.zeros(Y.shape[1])
    idx = np.zeros(len(best), int)
    count = fail = start = 0
    for stop in bounds:
        end = int(np.sum(1.0 / grid <= stop + 1.0e-9))
        for j in range(start, end, 192):
            p = 1.0 / grid[j : min(j + 192, end)]
            X = L @ f.basis(p[:, None])
            H = X.transpose(0, 2, 1) @ X
            inv = np.linalg.inv(np.linalg.cholesky(H))
            factor = np.linalg.eigvalsh(H)[:, [0, 3]]
            grad = (np.ascontiguousarray(X.transpose(0, 2, 1).reshape(-1, n)) @ Y).reshape(
                len(p), 4, -1
            )
            use, bad = maximize(grad, factor, H, inv, alpha(p, 13.0, MASS, PLX), best, idx, j)
            count += use
            fail += bad
        start = end
        p = 1.0 / grid[idx[0]]
        W = L @ f.basis(p)
        coeff = np.linalg.lstsq(W, y, rcond=None)[0]
        cap = alpha(p, 13.0, MASS, PLX)
        c = bounded(W, y, coeff, cap)
        assert abs(best[0] - (y @ y - np.sum((y - W @ c) ** 2))) < 0.001
        for method, v in [("fraction", best / rss), ("gain", best)]:
            w = int(np.sum(v[1 : ntrial + 1] >= v[0]))
            u = int(np.sum(v[ntrial + 1 :] >= v[0]))
            summary = dict(
                model=model,
                slow_period=slow["period_d"],
                slow_ecc=slow["ecc"],
                low=1,
                high=stop,
                seed=seed,
                frequencies=end,
                period=p,
                limit=cap,
                axis=np.linalg.norm(c.reshape(2, 2), 2),
                gain=best[0],
                score=method,
                statistic=v[0],
                wild_count=w,
                gaussian_count=u,
                trials=ntrial,
                wild_p=(w + 1) / (ntrial + 1),
                gaussian_p=(u + 1) / (ntrial + 1),
                iterations=count,
                unconverged=fail,
            )
            out.append(summary)
            print(
                model,
                stop,
                method,
                round(p, 3),
                round(best[0], 3),
                summary["wild_p"],
                summary["gaussian_p"],
                fail,
                flush=True,
            )
    return out


def main():
    out = []
    for i, (name, scenario, shape, params) in enumerate(
        [
            ("joint", "standard", "circular", dict(sample="B+ir")),
            ("Gaia only", "Gaia only", "circular", dict(sample="B")),
            ("eccentric", "standard", "eccentric", dict(sample="B+ir")),
            ("rescaled", "rescaled", "circular", dict(sample="B+ir", gaia_err="null", rho=0.5)),
        ]
    ):
        r = next(
            z
            for z in read("results/al_kepler.csv")
            if z["scenario"] == scenario and z["limit"] == "free" and z["shape"] == shape
        )
        out += run(name, Fit(plx="fixed", **params), r, 141230 + i)
        save("results/al_cap.csv", out)


if __name__ == "__main__":
    main()
