"""Can telluric residuals change the CD-35 2722 B period comparison?

Use the actual published velocities, including the two dates for which
the extracted spectral products were not public. Keep estimates obtained
from the same photons on different rows and never combine them as new RVs.
"""
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import minimize

from cd_check import periodogram
from inventory import save
from orbits import ecc_anomaly
from queries import catalog
from spectra import PARANAL

iers.conf.auto_max_age = None


def site(jd):
    target = catalog()["2885863400350524160"]
    coord = SkyCoord(float(target["ra"]) * u.deg, float(target["dec"]) * u.deg)
    t = Time(jd, scale="tdb", format="jd", location=PARANAL)
    obs = t
    for _ in range(3):
        obs = t - obs.light_travel_time(coord)
    return coord.radial_velocity_correction(obstime=obs).to_value("km/s")


def bases(t, earth, remove, p=None, e=0.0, ph=0.0):
    d = [np.ones(t.shape)]
    if remove:
        d.append(earth)
    if p is not None:
        x = ecc_anomaly(t / p + ph, e)
        d.extend(
            [
                (1.0 - e ** 2) * np.cos(x) / (1.0 - e * np.cos(x)),
                np.sqrt(1.0 - e ** 2) * np.sin(x) / (1.0 - e * np.cos(x)),
            ]
        )
    return np.column_stack(d)


def profile(t, y, w, b, which, reflex, predict=None):
    lo, hi = which
    fit = lambda q, sel: bases(t[sel], b[sel], reflex, *q)

    def solve(q, sel, full=False):
        x = fit(q, sel)
        z = x * w[sel, None]
        beta = np.linalg.lstsq(z, y[sel] * w[sel], rcond=None)[0]
        v = bases(t, b, reflex, *q) @ beta
        chi = np.sum(((v - y) * w)[sel] ** 2)
        if not full:
            return chi
        return chi, beta, v, np.linalg.inv(z.T @ z)

    train = np.arange(len(y)) if predict is None else np.arange(len(y))[:-predict]
    null, beta0, v0, _ = solve((), train, True)
    # Coarse phase and eccentricity search followed by local refinement from
    # distinct seeds. These are conditional fit comparisons, not posteriors.
    best = []
    for p in np.linspace(lo, hi, 17):
        for e in [0.0, 0.28, 0.54]:
            for ph in [0.0] if e == 0.0 else np.arange(8) / 8.0:
                q = (p, e, ph)
                best.append((solve(q, train), q))
    seeds = [sorted(best)[0][1]]
    for _, q in sorted(best):
        if abs(q[1] - seeds[0][1]) > 0.1 or abs(q[2] - seeds[0][2]) > 0.22:
            seeds.append(q)
        if len(seeds) == 3:
            break
    fits = [
        minimize(
            lambda x: solve(x, train),
            q,
            method="L-BFGS-B",
            bounds=[(lo, hi), (0.0, 0.75), (-2.0, 3.0)],
            options=dict(ftol=1.0e-11),
        )
        for q in seeds
    ]
    result = min(fits, key=lambda s: s.fun)
    p, e, ph = result.x
    cost, beta, v, cov = solve(result.x, train, True)
    return dict(
        band_low=lo,
        band_high=hi,
        n_fit=len(train),
        remove_berv=reflex,
        best_d=p,
        e=e,
        phase=ph % 1,
        K=np.linalg.norm(beta[-2:]),
        chi_null=null,
        chi=cost,
        gain=null - cost,
        dof=len(train) - len(beta) - 3,
        offset=beta[0],
        b_slope=beta[1] if reflex else "",
        slope_fixed_se=np.sqrt(cov[1, 1]) if reflex else "",
        holdout_chi=np.sum(((y - v) * w)[len(train) :] ** 2) if predict else "",
        null_holdout_chi=np.sum(((y - v0) * w)[len(train) :] ** 2) if predict else "",
        rms_ms=np.mean((y[train] - v[train]) ** 2) ** 0.5,
    )


def run():
    raw = pd.read_csv("results/cd_reductions.csv")
    r = raw[raw.model == "nominal"].reset_index(drop=True)
    header = pd.read_csv("input/crires_headers.csv")
    t, y, err = np.loadtxt("input/cd_rv.dat").T
    b = site(t)
    k = np.argmin(abs(header.bjd_tdb.values[:, None] - t), axis=0)
    shared = np.min(abs(header.bjd_tdb.values[:, None] - t), axis=0) < 0.15
    assert shared.sum() == 21
    check = b[shared] - header.bary_kms.to_numpy()[k[shared]]
    print("median and max difference in BERV km/s", np.median(abs(check)), max(abs(check)))
    assert max(abs(check)) < 0.15
    save(
        "results/cd_earth.csv",
        [
            dict(
                row=1 + i,
                bjd_tdb=t[i],
                published=y[i],
                err=err[i],
                bary=b[i],
                public_overlap=shared[i],
                file=header.file[k[i]] if shared[i] else "",
                header_bary=header.bary_kms[k[i]] if shared[i] else "",
            )
            for i in range(len(t))
        ],
    )
    curves = []
    params = []
    data = [
        ("published 23", t, y, err, b),
        ("published common", t[shared], y[shared], err[shared], b[shared]),
        (
            "new extraction common",
            t[shared],
            r.raw_ms.to_numpy()[k[shared]],
            np.hypot(60.0, r.internal_ms.to_numpy()[k[shared]]),
            b[shared],
        ),
    ]
    for tag, day, v, s, x in data:
        for remove in [False, True]:
            for noise in ["equal", "quoted", "plus 60"]:
                w = {
                    "equal": np.ones(len(v)) / 60.0,
                    "quoted": 1.0 / s,
                    "plus 60": 1 / np.hypot(s, 60.0),
                }[noise]
                test = periodogram(day, v, w, x if remove else None)
                curves.append(dict(series=tag, remove_berv=remove, errors=noise, **test))
                if noise == "equal":
                    continue
                for band in [(107.0, 123.0), (157.0, 188.0)]:
                    for held in [None, 3] if tag == "published 23" else [None]:
                        res = profile(day - t[0], v, w, x, band, remove, held)
                        params.append(dict(series=tag, errors=noise, **res))
    save("results/cd_period_stress.csv", curves)
    save("results/cd_alias_stress.csv", params)


if __name__ == "__main__":
    run()
