"""Fit a sampling distribution for the known eccentric RV mode of Gaia-3.

These data construct only a proposal. The final weight divides by its
density and evaluates the joint dynamical model on the actual Rvs.
"""
import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_t
from measurements import P, read, col, save
from model import T

F = P / "tmp/rv_proposal.npz"


def fit():
    rows = [r for r in read("rv21") if int(r["main"])]
    j = np.array([["HIRES", "HN", "NEID2", "NEID3"].index(r["inst"]) for r in rows])
    t = col(rows, "bjd_tdb") - 2459962.5
    sig = col(rows, "err")
    # Pilot only. The final RV model includes exact perspective.
    y = col(rows, "rv") - 0.16022 * t / 365.25

    def rv(x):
        a, b, c, d, e = x[:, :5].T[:, :, None]
        M = T * ((t - c) / a)
        M -= T * np.rint(M / T)
        E = M + np.sign(M) * b * 0.85
        for i in range(10):
            E -= (E - b * np.sin(E) - M) / (1.0 - b * np.cos(E))
        assert np.max(abs(E - b * np.sin(E) - M)) < 1.0e-9
        cos = np.cos(E)
        sn = np.sqrt(1.0 - b * b) * np.sin(E)
        val = np.exp(e) * (((cos - b) * np.cos(d) - sn * np.sin(d)) / (1.0 - b * cos) + b * np.cos(d))
        z = y - val
        w = 1.0 / (np.exp(2.0 * x[:, 5 + j]) + sig ** 2)
        u = 0.0
        for k in range(4):
            v = j == k
            A = w[:, v].sum(1)
            z[:, v] -= ((w[:, v] * z[:, v]).sum(1) / A)[:, None]
            u = u - 0.5 * np.log(A)
        return u + 0.5 * (np.log(w) - w * z * z).sum(1)

    mu = np.r_[331.533, 0.94594, 0.094, np.deg2rad(208.97), np.log([84.32, 5.64, 2.76, 3.0, 0.61])]
    S = np.diag(np.array([0.016, 0.0018, 0.043, 0.020, 0.034, 0.32, 0.14, 0.27, 1.1]) ** 2)
    rng = np.random.default_rng(47308)
    logs = []
    for k in range(5):
        g = multivariate_t(mu, S, df=7)
        x = g.rvs(size=12288, random_state=rng)
        good = limits(x)
        z = x[good]
        w = np.hstack([rv(z[i : i + 512]) for i in range(0, len(z), 512)]) - g.logpdf(z)
        norm = logsumexp(w) - np.log(len(x))
        w = np.exp(w - logsumexp(w))
        mu = w @ z
        S = np.cov(z.T, aweights=w)
        logs.append(
            dict(
                step=k,
                n=len(x),
                ess=1.0 / (w @ w),
                maxweight=max(w),
                log_integral=norm,
                period=mu[0],
                ecc=mu[1],
                K=w @ np.exp(z[:, 4]),
            )
        )
        print(logs[-1], flush=True)
    assert logs[-1]["ess"] > 2000
    save(P / "results/rv_pilot.csv", logs)
    np.savez(F, mu=mu, cov=S)


def limits(x):
    a, b, c, d, e = x[:, :5].T
    return (
        (a > 320)
        & (a < 345)
        & (b > 0.50)
        & (b < 0.99)
        & (np.abs(c) < 5)
        & (d > 0)
        & (d < T)
        & (e > 0)
        & (e < np.log(400.0))
        & np.all((x[:, 5:] > np.log(0.1)) & (x[:, 5:] < np.log(150.0)), axis=1)
    )


if __name__ == "__main__":
    fit()
