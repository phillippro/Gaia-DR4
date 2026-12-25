"""Power of a simple RV constancy test at observed dates.

Compute the exact noise tail conditional on the orbit. Random orientation,
eccentricity and phase are integrated using scrambled low-discrepancy points.
The test asks only whether RV varies. It need not recover the true period.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2, ncx2, qmc

from blake import GJ
from inventory import save
from orbits import KM, MJ, TAU, YR, ecc_anomaly
from rv1510 import HOST, MASS

PSEL = np.array(
    [
        1.0,
        2.0,
        3.0,
        5.0,
        7.0,
        10.0,
        20.0,
        30.0,
        32.0,
        40.31815197,
        50.0,
        75.0,
        82.15,
        100.0,
        109.59,
        160.0,
        171.39,
        200.0,
        250.0,
        300.0,
        377.72,
        450.0,
        750.0,
        965.0,
        1900.0,
    ]
)
MSEL = np.array([0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 12.0, 13.0])


def observe(sid):
    if sid == GJ:
        d = pd.read_csv("results/blake_times.csv", dtype={"source_ids": str})
        d = d[d.source_ids == GJ]
        t = d.hjd.values
    elif sid == HOST:
        d = pd.read_csv("results/rv1510.csv")
        t = d.tcb_from_2017.values
    return t - t[0], d.rv_kms.values, d.sigma_kms.values


def semiamplitude(p, m, host):
    # Circular edge-on K. Inclination and eccentricity enter separately below.
    return TAU * KM * (m / (m + host)) * ((m + host) / MJ / YR ** 2 / p) ** (1 / 3)


def units(periods, t, e_max, draws):
    """Dimensionless velocities at unit circular edge-on amplitude."""
    q = draws[:, 0]
    ci = draws[:, 1]
    w = draws[:, 2] * TAU
    e = e_max * draws[:, 3]
    p = periods[:, None]
    x = ecc_anomaly(t[None, None, :] / p[:, :, None] + q[None, :, None], e[None, :, None])
    vv = -np.sin(w)[:, None] * np.sin(x) + np.cos(w)[:, None] * np.sqrt(1.0 - e ** 2)[
        :, None
    ] * np.cos(x)
    return np.sqrt(1.0 - ci ** 2)[:, None] * vv / (1.0 - e[:, None] * np.cos(x))


def metrics(y, err):
    df = int(np.isfinite(err).sum()) - 1
    threshold = chi2.isf(0.01, df)
    w = err ** -2
    q = ((y - np.average(y, weights=w)) ** 2) @ w
    lam = np.r_[0.0, np.geomspace(1.0e-7, 500.0, 3800)]
    det = ncx2.sf(threshold, df, lam)
    quiet = ncx2.cdf(q, df, lam)
    assert abs(det[0] - 0.01) < 1.0e-10 and quiet[-1] < 1.0e-20

    def probabilities(u, k):
        x = np.sum(u * u * w, axis=-1) - (u @ w) ** 2 / w.sum()
        nl = k[:, :, None] ** 2 * np.maximum(x, 0)[:, None, :]

        def avg(tab):
            return np.interp(nl, lam, tab).mean(axis=-1)

        return avg(det), avg(quiet)

    return dict(chi2_obs=q, df=df, p_const=chi2.sf(q, df), critical_chi2=threshold), probabilities


def run(power=12):
    conf = {
        GJ: [
            (h, j, 0.0)
            for h, j in [
                (65.0, 0.0),
                (50.0, 0.0),
                (82.0, 0.0),
                (65.0, 0.25),
                (65.0, 0.5),
                (82.0, 0.25),
            ]
        ],
        HOST: [
            (MASS, j, o) for j, o in [(0.0, 1.0), (0.0, 0.0), (0.0, np.inf), (0.5, 1.0), (1.0, 1.0)]
        ],
    }
    rows = []
    detail = []
    for z, (sid, cases) in enumerate(conf.items()):
        t, y, s = observe(sid)
        for e_max in [0.0, 0.6]:
            u = qmc.Sobol(4, scramble=True, seed=36397 + z * 111 + int(e_max * 10)).random_base2(
                power
            )
            for ix, (h, j, o) in enumerate(cases):
                err = np.hypot(s, j)
                err[-1] = np.hypot(err[-1], o)
                info, prob = metrics(y, err)
                opts = dict(
                    source_id=sid,
                    host_mj=h,
                    e_max=e_max,
                    jitter_kms=j,
                    offset_sigma_kms=o,
                    orientations=len(u),
                    **info
                )
                signal = units(PSEL, t, e_max, u)
                k = semiamplitude(PSEL[:, None], MSEL[None, :], h)
                var, cdf = prob(signal, k)
                for i, p in enumerate(PSEL):
                    for l, m in enumerate(MSEL):
                        rows.append(
                            dict(
                                **opts,
                                period_d=p,
                                mass_mj=m,
                                K_edge=k[i, l],
                                power=var[i, l],
                                quiet_prob=cdf[i, l]
                            )
                        )
                if ix > 0:
                    continue
                # Fine grid only for the main plot. Irregular sampling can cause narrow
                # blind periods between points, so always tabulate exact examples too.
                dperiod = np.unique(np.r_[PSEL, np.geomspace(1.0, 1900.0, 370)])
                for start in range(0, len(dperiod), 20):
                    periods = dperiod[start : start + 20]
                    signal = units(periods, t, e_max, u)
                    k = semiamplitude(periods[:, None], MSEL[None, :], h)
                    var, cdf = prob(signal, k)
                    for i, p in enumerate(periods):
                        for l, m in enumerate(MSEL):
                            detail.append(
                                dict(
                                    source_id=sid,
                                    e_max=e_max,
                                    period_d=p,
                                    mass_mj=m,
                                    power=var[i, l],
                                    quiet_prob=cdf[i, l],
                                )
                            )
            print(sid, e_max, flush=True)
    save("results/rv_power.csv", rows)
    save("results/rv_power_grid.csv", detail)


if __name__ == "__main__":
    run()
