"""Aperture, detrending and phase controls. These are contrasts on the same samples."""

import argparse
import itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import median_abs_deviation as mad
from bridge import here, pair, primitive, stamps, pixels


def phase(x, p):
    return (x + p * 0.5) % p - p * 0.5


def reduce(a):
    dt = a.texp
    f = a.flux

    def smooth(y, step):
        return (
            pd.Series(y)
            .rolling(round(step / dt), center=True, min_periods=4)
            .median()
            .values
        )

    keep = np.hypot(a.cx - smooth(a.cx, 0.45), a.cy - smooth(a.cy, 0.45)) < 0.05
    keep &= abs(a.t - 2561.2739) > 0.25
    keep &= abs(f - smooth(f, 0.16)) < 7.5 * mad(np.diff(f), scale="normal") / np.sqrt(
        2
    )
    t = a.t[keep]
    k = max(1, round(600 / 86400 / dt))
    chunks = np.r_[0, 1 + np.where(np.diff(t) > 1.45 * dt)[0], len(t)]
    idx = np.concatenate([np.arange(i, j, k) for i, j in itertools.pairwise(chunks)])
    n = np.diff(np.r_[idx, len(t)])

    def mean(x):
        return np.add.reduceat(x[keep], idx) / n

    curves = {}
    for npix in [3, 5, 9, 13]:
        ap = np.argsort(np.hypot(a.x - a.xy0[0], a.y - a.xy0[1]))[:npix]
        pos = a.grid.all_world2pix(a.field[["ra", "dec"]].to_numpy(), 0)
        fluxes = (
            pixels.prf(pos[:, 0], pos[:, 1], 0.8, 0.8, 0)[:, ap].sum(1)
            * a.field.relative_flux.to_numpy()
        )
        dil = fluxes[0] / fluxes.sum()
        raw = a.f[:, ap].sum(1)
        skies = {str(npix): a.sky}
        if npix == 5:
            outer = a.f[:, a.back]
            skies.update(
                sky_trimmed=np.mean(np.sort(outer, axis=1)[:, 4:-4], axis=1),
                sky_even=np.median(outer[:, ::2], axis=1),
                sky_odd=np.median(outer[:, 1::2], axis=1),
            )
        for label, sky in skies.items():
            v = raw - len(ap) * sky
            y = (mean(v) / np.median(v) - 1) * 1e6
            white = mad(np.diff(y), scale="normal") / np.sqrt(2)
            curves[label] = (y, dil, white)
    aux = np.c_[mean(a.cx), mean(a.cy), mean(a.sky)]
    return mean(a.t), dt * n, curves, aux, k / n


def harmonic(t, y, T0, orb, order):
    good = np.ones(len(y), dtype=bool)
    for c in T0:
        good &= abs(phase(t - c, orb)) > 0.15
    p = 2 * np.pi * (t[:, None] - T0[0]) * np.arange(1, order + 1) / orb
    base = np.c_[np.ones(len(t)), t - np.mean(t), np.cos(p), np.sin(p)]
    beta = np.linalg.lstsq(base[good], y[good], rcond=None)[0]
    return base @ beta


def profile(x, w, b, u, duration, side):
    hw = duration / 2
    mu = np.sqrt(1.0 - b * b)
    lo = np.clip((x - 0.5 * w) / hw, -1, 1)
    hi = np.clip((x + 0.5 * w) / hw, -1, 1)
    if side:
        return -(hw / w) * (hi - lo)
    return (
        (hw / w)
        * ((1 - u) * (hi - lo) + u * mu * (primitive(hi) - primitive(lo)))
        / (1 - u + u * mu)
    )


def compare(
    records,
    pars,
    rule,
    aperture="5",
    hours=7,
    degree=1,
    delta=0.0,
    auxiliary=False,
    white=False,
    ignore_dil=False,
    order=4,
    exposure=True,
    short=False,
):
    ref = [pars.tc, pars.occ]
    out = []
    for sc, (t, w, curves, aux, nfrac), noise in records:
        if sc == 1751:
            continue
        y, dil, std = curves[aperture]
        trend = harmonic(t, y, ref, pars.P, order)
        stdratio = std / curves["5"][2]
        sigma = noise.white_ppm * stdratio * np.sqrt(nfrac)
        red = 0 if white else noise.red_ppm * stdratio
        for side, c in enumerate(ref):
            for cycle in np.unique(np.rint((t - c) / pars.P).astype(int)):
                if not short and sc == 72 and cycle == -1 and side == 0:
                    continue
                tt = (t - c - cycle * pars.P) * 24
                i = abs(tt) < hours
                x = tt[i]
                wing = 1.3 if not side else 1.703
                if min((x < -wing).sum(), (x > wing).sum(), (abs(x) < 1).sum()) < 3:
                    continue
                width = w[i] * 24
                template = profile(
                    x - delta / 60,
                    width if exposure else 0.00001,
                    pars.b,
                    pars.u,
                    pars.D_occ_h if side else pars.D_h,
                    side,
                )
                if not ignore_dil:
                    template *= dil
                C = np.diag(sigma[i] ** 2) + red**2 * np.exp(
                    -abs(x[:, None] - x) * 60 / 50.0
                )
                X = np.vander(x, degree + 1)
                if auxiliary:
                    z = aux[i]
                    X = np.c_[X, (z - z.mean(axis=0)) / z.std(axis=0)]
                prec = cho_solve(cho_factor(C), template)
                P = cho_solve(cho_factor(C), X)
                prec -= P @ np.linalg.solve(X.T @ P, X.T @ prec)
                h = prec @ template
                r = prec @ y[i]
                out.append(
                    dict(
                        case=rule,
                        side=side,
                        sector=sc,
                        cycle=cycle,
                        dilution=dil,
                        peak=r / h,
                        err=h**-0.5,
                        h=h,
                        r=r,
                        trend=prec @ trend[i],
                    )
                )
    return out


def summary(df):
    sums = []
    for (case, side), g in df.groupby(["case", "side"], sort=False):
        peak = g.r.sum() / g.h.sum()
        err = g.h.sum() ** -0.5
        loo = np.array(
            [
                z.r.sum() / z.h.sum()
                for z in [g[g.sector != sc] for sc in g.sector.unique()]
            ]
        )
        sums.append(
            dict(
                case=case,
                side=side,
                n=len(g),
                peak_ppm=peak,
                gls_err_ppm=err,
                positive=(g.peak > 0).sum(),
                leave_sector_min=loo.min(),
                leave_sector_max=loo.max(),
                chi2=np.sum(g.h * (g.peak - peak) ** 2),
                harmonic_leakage_ppm=g.trend.sum() / g.h.sum(),
                max_event_leakage_ppm=np.max(abs(g.trend / g.h)),
            )
        )
    return pd.DataFrame(sums)


def main(raw):
    base = (
        pd.read_csv(pair / "results/posterior.csv")
        .query("model=='A1'")
        .set_index("parameter")
        .p50
    )
    noise = (
        pd.read_csv(pair / "results/sectors.csv").query("star=='A'").set_index("sector")
    )
    records = [(a.s, reduce(a), noise.loc[a.s]) for a in stamps(raw)]
    rows = compare(records, base, "reference")
    for key in ("3", "9", "13", "sky_trimmed", "sky_even", "sky_odd"):
        rows += compare(records, base, "aperture_" + key, aperture=key)
    for half_width in [3, 4.5, 7, 10]:
        for deg in [1, 2]:
            rows += compare(
                records, base, f"{half_width}h_poly_{deg}", hours=half_width, degree=deg
            )
    for shift in [-10, -5, 5, 10]:
        rows += compare(records, base, f"shift_{shift}m", delta=shift)
    for option, name in [
        (dict(auxiliary=True), "aux_xy_bg"),
        (dict(short=True), "allow_short"),
        (dict(ignore_dil=True), "no_dilution"),
        (dict(white=True), "white"),
        (dict(exposure=False), "instantaneous"),
        (dict(order=2), "2harm"),
        (dict(order=8), "8harm"),
    ]:
        rows += compare(records, base, name, **option)
    table = pd.DataFrame(rows)
    tab = summary(table)
    cols = [
        "case",
        "side",
        "n",
        "peak_ppm",
        "gls_err_ppm",
        "positive",
        "harmonic_leakage_ppm",
    ]
    print(tab[cols].round(1).to_string(index=False))
    tab.to_csv(here / "controls.csv", index=False, float_format="%.9g")
    table.query("case=='reference'").to_csv(
        here / "events.csv", index=False, float_format="%.9g"
    )
    assert len(table.query("case=='reference'")) == 19


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=pair / "pix3/raw")
    main(ap.parse_args().raw)
