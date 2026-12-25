"""Photocentre dilution on AL 189 B when the orbiting body emits light.

Treat the secondary's share of total light as a fraction of its share of
total mass, separately in G and Ks. The dark reference posterior is
reweighted after matching the angular motion in G and explicitly refitting
linear astrometric nuisance parameters. No flux-mass law is assumed.
"""
import numpy as np

from aljoint import PLX, Fit
from inventory import read, save
from orbits import KM, MJ, TAU, YR, alpha, ecc_anomaly


def mapped(m, host, k):
    lo = m.copy()
    hi = 10.0 * host / (1.0 - k) ** 3
    goal = m / (m + host) ** (2.0 / 3.0)
    for _ in range(60):
        z = 0.5 * (lo + hi)
        gt = (1.0 - k) * z / (host + z) ** (2.0 / 3.0) > goal
        hi = np.where(gt, z, hi)
        lo = np.where(gt, lo, z)
    assert np.allclose((1.0 - k) * z / (host + z) ** (2.0 / 3.0), goal, rtol=1.0e-10)
    jac = (1.0 - 2.0 / 3 * m / (host + m)) / (1.0 - 2.0 / 3 * z / (host + z))
    return z, jac


def evaluate(f, rows):
    get = lambda k: np.array([float(r[k]) for r in rows])
    p, m, M, amp, ci, e, w, n, L, K = map(
        get, "period mass host axis cosi ecc omega node longitude K".split()
    )
    assert np.max(abs(amp - alpha(p, m, M, PLX))) < 1.0e-7
    i = f.part != "A"
    t = f.t[i]
    E = ecc_anomaly(t[None, :] / p[:, None] + ((L - w) / TAU)[:, None], e[:, None])
    c = np.cos(E) - e[:, None]
    s = np.sin(E) * np.sqrt(1.0 - e[:, None] ** 2)
    U = c * np.cos(w)[:, None] - s * np.sin(w)[:, None]
    V = s * np.cos(w)[:, None] + c * np.sin(w)[:, None]
    sn = np.sin(n)[:, None]
    cn = np.cos(n)[:, None]
    x, y = f.east[i], f.north[i]
    u = amp[:, None] * (U * (sn * x + cn * y) + ci[:, None] * V * (cn * x - sn * y))
    W = f.R[:, i].T
    residual = f.r - u @ W
    ir = (u * (f.part[i] == "IR")) @ W
    dot = np.sum(residual * ir, axis=1)
    sq = np.sum(ir * ir, axis=1)
    seeds = np.array([r["seed"] for r in rows])

    def quant(y, v):
        idx = np.argsort(y[v > 0.0])
        z = y[v > 0.0][idx]
        ss = v[v > 0.0][idx]
        grid = (np.cumsum(ss) - 0.5 * ss) / ss.sum()
        return np.interp([0.05, 0.50, 0.95], grid, z)

    for g, k in [
        (0.0, 0.0),
        (0.0, 0.25),
        (0.0, 0.50),
        (0.0, 0.75),
        (0.10, 0.10),
        (0.10, 0.25),
        (0.10, 0.5),
        (0.25, 0.25),
        (0.25, 0.50),
        (0.25, 0.75),
        (0.4, 0.6),
    ]:
        a, jac = mapped(m, M, g)
        r = (1.0 - k) / (1.0 - g)
        delta = 1.0 - r
        weight = jac * (a < M) * np.exp(-delta * dot - 0.5 * delta ** 2 * sq)
        if weight.sum() <= 0.0:
            continue
        beta = a / (M + a)
        semi = K / (1.0 - g)
        assert np.max(abs((1.0 - g) * alpha(p, a, M, PLX) - amp)) < 1.0e-7
        assert (
            np.max(
                abs(
                    semi
                    - TAU
                    * KM
                    * (p / YR) ** (2.0 / 3.0)
                    * ((a + M) / MJ) ** (1.0 / 3.0)
                    * beta
                    * np.sqrt(1 - ci ** 2)
                    / p
                    / np.sqrt(1 - e * e)
                )
            )
            < 1.0e-6
        )
        mass = quant(a, weight)
        vel = quant(semi, weight)
        reps = [quant(a, weight * (seeds == seed))[1] for seed in np.unique(seeds)]
        yield dict(
            model=rows[0]["model"],
            light_to_mass_G=g,
            light_to_mass_Ks=k,
            axis_ratio_Ks_G=r,
            n=len(rows),
            kept=int((weight > 0).sum()),
            weight_ess=weight.sum() ** 2 / (weight @ weight),
            max_fraction=weight.max() / weight.sum(),
            G_light_median=quant(beta * g, weight)[1],
            Ks_light_median=quant(beta * k, weight)[1],
            mass05=mass[0],
            mass50=mass[1],
            mass95=mass[2],
            K05=vel[0],
            K50=vel[1],
            K95=vel[2],
            delta_between_chains=abs(reps[0] - reps[1]),
        )


def main():
    samples = read("results/al_samples.csv")
    out = []
    for model, opts in [
        ("Kepler", {}),
        ("rescaled", dict(gaia_err="null", rho=0.5)),
        ("circular", {}),
        ("calibrated", dict(err="calibrated")),
    ]:
        out.extend(evaluate(Fit(**opts), [r for r in samples if r["model"] == model]))
    save("results/al_light.csv", out)


if __name__ == "__main__":
    main()
