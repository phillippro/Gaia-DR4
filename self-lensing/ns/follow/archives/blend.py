"""GALEX AIS 35, visits 1 and 2. Fit bright Gaia stars jointly using photon counts."""

import os, io
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import minimize, least_squares
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time

BASE = Path(__file__).resolve().parent
P = Path(os.getenv("ARC_CACHE", BASE / "cache"))
source = "1957170078000152064"


def getfield():
    lines = [
        r
        for r in (P / "field.tsv").read_text().splitlines()
        if r and not r.startswith("#")
    ]
    cat = pd.read_csv(
        io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t", dtype=str
    )
    for k in cat.columns[1:]:
        cat[k] = pd.to_numeric(cat[k], errors="coerce")
    assert cat.Source.eq(source).sum() == 1
    return cat


def stamp(image, x, y, w=9):
    i, j = round(float(x)), round(float(y))
    yy, xx = np.mgrid[j - w : j + w + 1, i - w : i + w + 1]
    return xx.ravel(), yy.ravel(), image[yy, xx].astype(float).ravel()


def psf(x, y, alpha, beta):
    return (beta - 1) / (np.pi * alpha**2) * (1 + (x * x + y * y) / alpha**2) ** (-beta)


def calibrate(image, xy):
    nei = cKDTree(xy).query(xy, k=2)[0][:, 1]
    fits = []
    for x, y in xy[nei > 13]:
        xx, yy, d = stamp(image, x, y)
        r = np.hypot(xx - x, yy - y)
        bg = d[r > 7].mean()
        n = d[r < 5].sum() - bg * (r < 5).sum()
        if not 150 < n < 2800:
            continue

        def res(v):
            dx, dy, a, b, m, g = v
            z = psf(xx - x - dx, yy - y - dy, a, b) * m + g
            return 2 * (np.sqrt(d + 0.375) - np.sqrt(z + 0.375))

        fit = least_squares(
            res,
            [0, 0, 2.5, 2.6, n, np.clip(bg, 0.02, 2)],
            bounds=([-2, -2, 0.9, 1.35, 1, 0.001], [2, 2, 7, 8, 10000, 3]),
        )
        dx, dy, a, b, m, g = fit.x
        width = 2 * a * np.sqrt(2 ** (1 / b) - 1) * 1.5
        if 3 < width < 8 and max(abs(dx), abs(dy)) < 1.6:
            fits.append([dx, dy, width, b])
    arr = np.array(fits)
    print(
        "calibrators", len(arr), np.quantile(arr, [0.16, 0.5, 0.84], axis=0), flush=True
    )
    return arr


def phot(image, expo, xy, dx, dy, width, beta):
    xx, yy, c = stamp(image, *xy[0])
    ex = expo[yy, xx].astype(float)
    a = width / (3 * np.sqrt(2 ** (1 / beta) - 1))
    m = (
        np.stack(
            [psf(xx - x - dx, yy - y - dy, a, beta) for x, y in xy]
            + [np.ones_like(c) * 0.01],
            axis=1,
        )
        * ex[:, None]
    )

    def f(v):
        mu = m @ v
        return np.sum(mu - c * np.log(mu)), m.T @ (1 - c / mu)

    opt = minimize(
        f,
        np.ones(m.shape[1]) * 0.5,
        jac=True,
        method="L-BFGS-B",
        bounds=[(1e-9, None)] * m.shape[1],
        options={"ftol": 1e-12},
    )
    assert opt.success or np.linalg.norm(opt.jac) < 0.001
    z = opt.x
    fisher = m.T @ (m / (m @ z)[:, None])
    return (
        z[:-1],
        np.sqrt(np.diag(np.linalg.inv(fisher)))[:-1],
        int(c.sum()),
        float(np.mean(ex)),
    )


def run():
    cat = getfield()
    summaries = []
    meta = []
    saved = []
    limits = []
    stress = []
    for visit, mjd in [(1, 53997.79047453704), (2, 54297.30694444445)]:
        year = Time(mjd, format="mjd").jyear
        ra = cat.RA_ICRS + (year - 2016) * cat.pmRA.fillna(0) / 3.6e6 / np.cos(
            np.deg2rad(cat.DE_ICRS)
        )
        dec = cat.DE_ICRS + (year - 2016) * cat.pmDE.fillna(0) / 3.6e6
        for band in ["nd", "fd"]:
            path = P / f"AIS_35_000{visit}_sg49-{band}-cnt.fits.gz"
            image, head = fits.getdata(path, header=True)
            expo = fits.getdata(str(path).replace("-cnt", "-rrhr"))
            wcs = WCS(head)
            allxy = np.stack(wcs.world_to_pixel_values(ra, dec), axis=1)
            dist = np.linalg.norm(allxy - allxy[cat.Source.eq(source)][0], axis=1) * 1.5
            idx = np.argsort(dist)[:3]
            xy = allxy[idx]
            assert list(cat.Source.iloc[idx]) == [
                source,
                "1957170078000151808",
                "1957170078000152320",
            ]
            if band == "nd":
                arr = calibrate(image, allxy)
                dx, dy, width, beta = np.median(arr, axis=0)
                meta.append(
                    dict(
                        visit=visit,
                        mjd=mjd,
                        n_controls=len(arr),
                        dx_px=dx,
                        dy_px=dy,
                        fwhm_as=width,
                        beta=beta,
                    )
                )
                settings = [(dx, dy, width, beta)] + [tuple(a) for a in arr]
                zp = 20.08
                for a in [2.5, 4.0, 8.0]:
                    for w in [4.3, 4.8, 5.3]:
                        for u in [-0.2, 0, 0.2]:
                            for v in [-0.2, 0, 0.2]:
                                z = phot(image, expo, xy, dx + u, dy + v, w, a)[0]
                                stress.append([visit, a, w, u, v, z[0], z[0] / z.sum()])
            else:
                settings = [(0, 0, 4.5, 2.5)] + [
                    (xx, yy, fw, 2.5)
                    for fw in [4.0, 4.5, 5.0]
                    for xx in [-0.4, 0, 0.4]
                    for yy in [-0.4, 0, 0.4]
                ]
                zp = 18.82
                xx, yy, d = stamp(image, *xy[0])
                xx = xx.astype(int)
                yy = yy.astype(int)
                use = np.hypot(xx - xy[0, 0], yy - xy[0, 1]) <= 4
                k = int(d[use].sum())
                eff = []
                for sx, sy, fw, b in settings:
                    a = fw / (3 * np.sqrt(2 ** (1 / b) - 1))
                    weights = psf(xx - xy[0, 0] - sx, yy - xy[0, 1] - sy, a, b)
                    eff.append(float(np.sum(weights[use] * expo[yy[use], xx[use]])))
                limits.append([visit, k, min(eff)])
            sims = [phot(image, expo, xy, *cfg) for cfg in settings]
            flux, err, cts, seconds = sims[0]
            variants = np.stack([s[0] for s in sims[1:]])
            for k, i in enumerate(idx):
                ab = (
                    zp - 2.5 * np.log10(flux[k])
                    if flux[k] > 1e-6 and band == "nd"
                    else np.nan
                )
                summaries.append(
                    dict(
                        visit=visit,
                        band=band,
                        source_id=cat.Source.iloc[i],
                        dist_as=dist[i],
                        x0=xy[k, 0] + settings[0][0],
                        y0=xy[k, 1] + settings[0][1],
                        G=cat.Gmag.iloc[i],
                        bp_rp=cat["BP-RP"].iloc[i],
                        counts_box=cts,
                        mean_rrhr=seconds,
                        cps=flux[k],
                        formal_cps=err[k],
                        ab_nom=ab,
                        frac=flux[k] / flux.sum() if band == "nd" else np.nan,
                        v16=np.quantile(variants[:, k], 0.16),
                        v84=np.quantile(variants[:, k], 0.84),
                    )
                )
            if band == "nd":
                xx, yy, r = stamp(image, *xy[0])
                for x, y, count in zip(xx, yy, r):
                    saved.append([visit, x, y, int(count), expo[y, x]])
    from scipy.stats import chi2

    limits.append(["joint", sum(z[1] for z in limits), sum(z[2] for z in limits)])
    lim = pd.DataFrame(limits, columns=["visit", "counts_6as", "min_effective_s"])
    lim["cps95"] = 0.5 * chi2.ppf(0.95, 2 * (lim.counts_6as + 1)) / lim.min_effective_s
    lim["fuv_ab_95"] = 18.82 - 2.5 * np.log10(lim.cps95)
    lim.to_csv(BASE / "fuv_limits.csv", index=False, float_format="%.8g")
    pd.DataFrame(
        stress,
        columns=["visit", "beta", "fwhm_as", "off_x_px", "off_y_px", "cps", "frac"],
    ).to_csv(BASE / "sensitivity.csv", index=False, float_format="%.8g")
    print(lim)
    print(pd.DataFrame(summaries).round(4).to_string(index=False))
    pd.DataFrame(summaries).to_csv(BASE / "uv.csv", index=False, float_format="%.8g")
    pd.DataFrame(meta).to_csv(
        BASE / "registration.csv", index=False, float_format="%.12g"
    )
    pd.DataFrame(
        saved, columns=["visit", "x", "y", "photons", "effective_exposure_s"]
    ).to_csv(BASE / "nuv_stamps.csv", index=False)


if __name__ == "__main__":
    run()
