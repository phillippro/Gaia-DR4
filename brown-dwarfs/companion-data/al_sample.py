"""Local orbital interpretation of AL 189 B. These distributions are conditional.

The light of the putative additional object is neglected. The outer M star
constrains the parallax. The Gaia and VISTA reflex has one phase and size.
No posterior here incorporates the probability that the signal is spurious.
"""

import emcee
import numpy as np

from aljoint import MASS, MJ, PLX, Fit
from inventory import save
from orbits import KM, TAU, YR, ecc_anomaly


class Orbit:
    def __init__(self, f, eccentric=True):
        self.f = f
        self.eccentric = eccentric
        self.dim = 6 + 2 * int(eccentric)
        i = f.part != "A"
        self.t = f.t[i]
        self.x = f.east[i]
        self.y = f.north[i]
        W = f.R[:, i]
        self.H = W.T @ W
        self.r = W.T @ f.r
        circ = f.peak()
        c = np.array([circ[k] for k in "AFBG"]).reshape(2, 2)
        u, s, v = np.linalg.svd(c)
        self.node = np.arctan2(*u[:, 0])
        self.long = np.arctan2(-v[0, 1], v[0, 0])
        self.ci = -np.linalg.det(c) / s[0] ** 2
        self.p = circ["period_d"]
        # Rotate the node and mean longitude together so the two equally
        # probable RV reflections need not be sampled as separate modes.
        vel = self.motion(
            np.array(
                [
                    [np.log(self.p), np.log(circ["dark_mj"]), self.ci, 0.0, 0.0, MASS]
                    + ([0.0, 0.0] if self.eccentric else [])
                ]
            )
        )[0]
        assert np.max(abs(vel - f.basis(self.p)[i] @ c.ravel())) < 1.0e-5

    def unpack(self, x):
        lnP, lnM, ci, node, long, m = x.T[:6]
        if self.eccentric:
            a, b = x.T[6:]
            e = a * a + b * b
            omega = np.arctan2(b, a)
        else:
            e = ci * 0.0
            omega = e.copy()
        return np.exp(lnP), np.exp(lnM), ci, node + self.node, long + self.long, m, e, omega

    def prior(self, x):
        p, k, ci, n, l, m, e, w = self.unpack(x)
        return (
            (p > 480.0)
            & (p < 1200.0)
            & (k > 0.1)
            & (k < m)
            & (abs(ci) < 1)
            & (abs(x[:, 3]) < np.pi / 2)
            & (abs(x[:, 4]) < np.pi)
            & (m > 0.060 * MJ)
            & (m < 0.075 * MJ)
            & (e < 0.8)
        )

    def motion(self, x, summary=False):
        p, k, ci, n, l, m, e, w = self.unpack(x)
        a = (p / YR) ** (2 / 3.0) * ((k + m) / MJ) ** (1.0 / 3.0)
        rad = a * k / (k + m)
        amp = rad * PLX
        if summary:
            K = TAU * KM * rad / p * np.sqrt((1.0 - ci ** 2) / (1.0 - e ** 2))
            return dict(
                period=p,
                mass=k,
                host=m,
                ratio=k / m,
                axis=amp,
                relative_axis=a * PLX,
                au=a,
                ecc=e,
                K=K,
                cosi=ci,
                omega=w,
                node=n,
                longitude=l,
            )
        phi = self.t[None, :] / p[:, None] + ((l - w) / TAU)[:, None]
        E = ecc_anomaly(phi, e[:, None])
        c = np.cos(E) - e[:, None]
        s = np.sin(E) * np.sqrt(1.0 - e[:, None] ** 2)
        U = c * np.cos(w)[:, None] - s * np.sin(w)[:, None]
        V = s * np.cos(w)[:, None] + c * np.sin(w)[:, None]
        sn = np.sin(n)[:, None]
        cn = np.cos(n)[:, None]
        return amp[:, None] * (
            U * (sn * self.x + cn * self.y) + ci[:, None] * V * (cn * self.x - sn * self.y)
        )

    def loglike(self, pts):
        select = self.prior(pts)
        out = np.full(len(pts), -np.inf)
        if select.any():
            x = pts[select]
            model = self.motion(x)
            # Uniform host prior and log-uniform added mass conditional on host.
            out[select] = (
                model @ self.r
                - 0.5 * np.sum((model @ self.H) * model, axis=1)
                - np.log(np.log(x[:, 5] / 0.1))
            )
        return out

    def start(self, number, rng, start):
        vals = []
        while len(vals) < number:
            x = np.array(
                [
                    np.log(self.p) + rng.normal(0, 0.035),
                    np.log(rng.uniform(23.0, 64.0)),
                    self.ci + rng.normal(0, 0.23),
                    rng.normal(0, 0.25),
                    rng.normal(0, 0.25),
                    rng.uniform(0.0601, 0.0749) * MJ,
                ]
            )
            if self.eccentric:
                angle = rng.uniform(-np.pi, np.pi)
                rho = np.sqrt(rng.uniform(0.05, 0.72) if start else rng.uniform(0.0, 0.36))
                x = np.r_[x, rho * np.cos(angle), rho * np.sin(angle)]
            if self.prior(x[None, :])[0]:
                vals.append(x)
        return np.stack(vals)


def run(model, f, eccentric, seeds, nwalker=40, warm=960, steps=2400):
    m = Orbit(f, eccentric)
    samples = []
    diagnostics = []
    reports = []
    combined = []
    for j, seed in enumerate(seeds):
        rng = np.random.default_rng(seed)
        walkers = emcee.EnsembleSampler(
            nwalker,
            m.dim,
            m.loglike,
            vectorize=True,
            moves=[(emcee.moves.StretchMove(), 0.65), (emcee.moves.DEMove(), 0.35)],
        )
        walkers.random_state = np.random.RandomState(seed + 80).get_state()
        p = m.start(nwalker, rng, j)
        init = walkers.run_mcmc(p, warm, skip_initial_state_check=True)
        walkers.reset()
        walkers.run_mcmc(init, steps)
        chain = walkers.get_chain()
        tau = emcee.autocorr.integrated_time(chain, tol=0)
        x = chain.reshape(-1, m.dim)
        d = m.motion(x, True)
        combined.append(d)
        diagnostics.append(
            dict(
                model=model,
                seed=seed,
                walkers=nwalker,
                warm=warm,
                draws=steps,
                acceptance=np.mean(walkers.acceptance_fraction),
                max_tau=np.max(tau),
                median_period=np.median(d["period"]),
                median_K=np.median(d["K"]),
                median_mass=np.median(d["mass"]),
                median_e=np.median(d["ecc"]),
                ess_min=nwalker * steps / np.max(tau),
            )
        )
        ii = rng.choice(len(x), size=2048, replace=False)
        for i in ii:
            samples.append(dict(model=model, seed=seed, **{k: d[k][i] for k in d}))
        print(
            model,
            j,
            *(
                round(diagnostics[-1][k], 3)
                for k in [
                    "median_period",
                    "median_mass",
                    "median_e",
                    "median_K",
                    "max_tau",
                    "acceptance",
                ]
            ),
            flush=True
        )
    for k in combined[0]:
        z = np.concatenate([a[k] for a in combined])
        zq = np.quantile(z, [0.025, 0.05, 0.16, 0.5, 0.84, 0.95, 0.975])
        reports.append(
            dict(
                model=model,
                parameter=k,
                **dict(zip(["q025", "q05", "q16", "q50", "q84", "q95", "q975"], zq)),
                n=len(z),
                fraction_below_13=np.mean(z < 13.0) if k == "mass" else None,
                replica_spread=abs(np.median(combined[0][k]) - np.median(combined[1][k]))
            )
        )
    return samples, diagnostics, reports


def main():
    out = []
    diag = []
    summary = []
    for k, (name, opts, ecc) in enumerate(
        [
            ("circular", {}, False),
            ("Kepler", {}, True),
            ("rescaled", dict(gaia_err="null", rho=0.5), True),
            ("calibrated", dict(err="calibrated"), True),
        ]
    ):
        s, d, r = run(name, Fit(**opts), ecc, [671020 + k * 10, 671021 + k * 10])
        out += s
        diag += d
        summary += r
        save("results/al_samples.csv", out)
        save("results/al_chains.csv", diag)
        save("results/al_posterior.csv", summary)


if __name__ == "__main__":
    main()
