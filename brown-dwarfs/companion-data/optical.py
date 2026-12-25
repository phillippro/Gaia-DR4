"""Check the repeat optical spectra directly on their heliocentric log grids.

A common high-pass filter limits sensitivity to changes in throughput.
Correlations use a 7-point correlation curve evaluated on the
same pixels at every lag. Monte Carlo noise diagnostics are conditional on
the spectra, the masking, and the smoothing. No SDSS velocity is adopted as
a high-precision datum.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d as blur
from scipy.ndimage import minimum_filter1d

from atmosphere import C
from inventory import read, save
from legacy_rv import peak, projection, template
from sdss import rows

STEP = C * np.log(10.0) * 1.0e-4
GRID = np.arange(37900, 39710)
LAM = 10.0 ** (GRID * 0.0001)


def files(r):
    key = r["identifier"]
    candidates = [Path(f"raw/{s}_{key}.fits") for s in ["repeat", "sas", "spfull"]]
    if key == "9232406311282694144":
        candidates.append(Path("raw/j1316_boss.fits"))
    if key == "1485206059973896192":
        candidates.append(Path("input/plate1319_0524.fits"))
        candidates += sorted(Path("raw").glob("legacy13_*.fits"))
    return next((f for f in candidates if f.exists()), None)


def data(file, mjd):
    with fits.open(file) as a:
        h = a[0].header
        if len(a) > 1 and a[1].data is not None and "loglam" in (a[1].data.dtype.names or []):
            s = a[1].data
            assert h["MJD"] == int(mjd)
            x = s["loglam"].astype(float)
            y = s["flux"].astype(float)
            iv = s["ivar"].astype(float)
            ok = (s["and_mask"] == 0) & (iv > 0)
            width = s["wdisp"].astype(float)
        else:
            # Original DR7 spSpec files contain RMS, not inverse variance.
            f = a[0].data
            x = h["COEFF0"] + h["COEFF1"] * np.arange(f.shape[1])
            y = f[0].astype(float)
            ok = (f[3] == 0) & (f[2] > 0)
            iv = 1.0 / np.maximum(0.001, f[2]) ** 2
            width = np.ones_like(y)
        idx = np.rint(x * 1.0e4).astype(int) - GRID[0]
        m = (idx >= 0) & (idx < len(GRID))
        assert abs(np.diff(x).mean() - 0.0001) < 1.0e-8
        mismatch = (x * 1.0e4 - idx - GRID[0])[m]
        assert np.ptp(mismatch) < 0.01
        offset = np.mean(mismatch) * STEP
        keep = m & ok & np.isfinite(y + iv)
        f = np.zeros(len(GRID))
        w = np.zeros_like(f)
        f[idx[keep]] = y[keep]
        w[idx[keep]] = iv[keep]
        sigma = np.median(width[keep])
        assert 0.45 < sigma < 2.0
    for low, high in (
        (6270, 6320),
        (6850, 6960),
        (7150, 7350),
        (7570, 7710),
        (8120, 8170),
        (8210, 8390),
        (8900, 9010),
        (9280, 9800),
    ):
        w[(LAM > low) & (LAM < high)] = 0.0
    # Trim outliers with low weights from sky emission lines.
    prelim = (w > 0) & (LAM > 7300) & (LAM < 9100)
    w[w < 0.06 * np.median(w[prelim])] = 0
    smooth = blur(w, 24.0).clip(0.001)
    continuum = blur(f * w, 24.0) / smooth
    base = np.median(f[prelim])
    ok = (
        (continuum > base * 0.12)
        & (w > 0)
        & (abs(f - continuum) < 6.0 / np.sqrt(np.maximum(0.001, w)) + 1.3 * continuum)
    )
    norm = np.maximum(0.12 * base, continuum)
    y = np.where(ok, f / norm - 1.0, 0.0)
    weight = w * norm ** 2 * ok
    return y, weight, sigma, offset


def synthetic(d, start=6700, end=9180):
    y, w, sigma, offset = d
    use = (w > 0) & (LAM > start) & (LAM < end)
    grid, flux = template(2200, 20, "red", round(sigma * STEP, 1))
    v = np.arange(-200.0, 200.1, 2.0)
    x = C * np.log(LAM[use] / 10.0) + offset
    mat = np.interp(x[:, None] - v[None, :], grid, flux)
    s = np.linspace(-1.0, 1.0, len(x))
    score, amp, norm = projection(y[use], w[use], mat, np.stack([s ** k for k in range(4)], axis=1))
    est = peak(v, score, gap=120.0)
    return dict(
        model_rv=est["best_kms"],
        model_corr=est["score"] / norm,
        model_gain=amp[np.argmax(score)],
        n_good=use.sum(),
        pixel_width=sigma,
        grid_offset=offset,
    )


def process(a, g, draws, goal=1.6):
    y, w, s, offset = a
    sm = np.sqrt(max(0.35 ** 2, goal * goal - s * s))
    ok = w > 0
    vals = np.vstack([np.zeros_like(y), g.normal(size=(draws, len(y)))])
    vals = vals / np.sqrt(np.maximum(0.001, w)) + y
    v = blur(vals * ok, sm, axis=1) / np.maximum(0.1, blur(ok.astype(float), sm))
    # Broadest structure is sensitive to flux calibration. Remove it.
    v -= blur(v * ok, 14.0, axis=1) / np.maximum(0.1, blur(ok.astype(float), 14.0))
    return v


def direct(a, b, start, end, draws, seed, goal):
    rng = np.random.default_rng(seed)
    x = process(a, rng, draws, goal)
    y = process(b, rng, draws, goal)
    w = a[1] * b[1] / np.maximum(0.001, a[1] + b[1])
    ok = minimum_filter1d((w > 0).astype(int), size=7) > 0
    k = np.where(ok & (LAM > start) & (LAM < end))[0]
    if len(k) < 46:
        return
    wt = np.minimum(w[k], np.percentile(w[k], 94))
    wt /= wt.sum()

    def norm(x):
        x = x - (x * wt).sum(1)[:, None]
        return x / np.sqrt((wt * x * x).sum(1))[:, None]

    # Symmetrize which spectrum is interpolated. Take inner products at
    # integer offsets before cubic interpolation of the correlation curve.
    qx = norm(x[:, k])
    qy = norm(y[:, k])
    base = np.arange(-3, 4)
    z = np.stack(
        [0.5 * (wt * (norm(y[:, k + i]) * qx + norm(x[:, k - i]) * qy)).sum(1) for i in base]
    )
    spl = CubicSpline(base, z, axis=0)
    v = np.arange(-2.0, 2.0001, 0.005)
    cc = spl(v)
    best = cc.argmax(0)
    estimates = v[best] * STEP + b[3] - a[3]
    return dict(
        first_A=start,
        last_A=end,
        matched_width_px=goal,
        n_pix=len(k),
        r=cc[best[0], 0],
        delta_kms=estimates[0],
        mc_median=np.median(estimates[1:]),
        mc_sigma=(np.percentile(estimates[1:], 84) - np.percentile(estimates[1:], 16)) * 0.5,
        mc_samples=draws,
        seed=seed,
    )


def main():
    spec = {r["identifier"]: r for r in read("results/sdss.csv") if r["origin"] == "spec"}
    groups = defaultdict(list)
    measurements = []
    for rec in rows("raw/repeat_urls.csv"):
        r = spec[rec["specobjid"]]
        f = files(r)
        row = dict(
            source_id=r["source_id"],
            name=r["name"],
            identifier=r["identifier"],
            mjd=float(r["mjd"]),
            product=f or "",
            origin=r["subtype"],
            cz_kms=float(r["estimate_kms"]),
            cz_error=float(r["error_kms"]),
        )
        if f is not None:
            obs = data(f, row["mjd"])
            opt = synthetic(obs)
            row.update(opt)
            groups[r["source_id"]].append((row, obs))
        measurements.append(row)
    save(
        "results/sdss_products.csv",
        measurements,
        list(dict.fromkeys(k for r in measurements for k in r)),
    )
    diffs = []
    for sid, g in groups.items():
        for (ra, a), (rb, b) in combinations(sorted(g, key=lambda item: item[0]["mjd"]), 2):
            for start, end, goal in [
                (6700, 9180, 1.6),
                (6700, 8000, 1.6),
                (8000, 9180, 1.6),
                (6700, 9180, 2.2),
                (6700, 9180, 1.3),
            ]:
                q = direct(a, b, start, end, 384, 12205 + len(diffs), goal)
                if q is None:
                    continue
                diffs.append(
                    dict(
                        source_id=sid,
                        name=ra["name"],
                        first=ra["mjd"],
                        second=rb["mjd"],
                        subtype1=ra["origin"],
                        subtype2=rb["origin"],
                        catalog_delta=rb["cz_kms"] - ra["cz_kms"],
                        formal=np.hypot(ra["cz_error"], rb["cz_error"]),
                        template_delta=rb["model_rv"] - ra["model_rv"],
                        **q,
                    )
                )
    save("results/sdss_repeats.csv", diffs)


if __name__ == "__main__":
    main()
