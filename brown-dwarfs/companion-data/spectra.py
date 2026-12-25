"""Read ESO UVES 1-D products and calculate geometric velocity corrections.

Each order-merged product is topocentric. Never apply a second correction to
barycentric data. All interpolations for velocity shifts use log wavelength.
"""

from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate

iers.conf.auto_download = False
from inventory import read, save

C = 299792.458
PARANAL = EarthLocation.from_geodetic(-70.4045 * u.deg, -24.6272 * u.deg, 2635 * u.m)
TEMPLATE = ["vb10", "trap", "gj406"]


def worklist():
    for k in TEMPLATE:
        yield k, Path("raw/template_" + k + ".fits")
    for p in sorted(Path("raw").glob("uves_*.fits")):
        yield p.name.split("_")[1] + p.stem[-3:], p


def readuv(k, p):
    with fits.open(p) as f:
        h = f[0].header
        assert h["SPECSYS"] == "TOPOCENT" and f[1].header["TUNIT1"].lower() == "angstrom"
        ra = h["RA"]
        dec = h["DEC"]
        pos = SkyCoord(ra * u.deg, dec * u.deg)
        t = Time((h["MJD-OBS"] + h["MJD-END"]) / 2, format="mjd", scale="utc", location=PARANAL)
        b = pos.radial_velocity_correction(obstime=t).to_value("km/s")
        bjd = (t.tdb + t.light_travel_time(pos)).jd
        rec = dict(
            key=k,
            file=p.name,
            target=h["OBJECT"],
            mjd_start=h["MJD-OBS"],
            mjd_mid=t.mjd,
            bjd_tdb=bjd,
            exptime_s=h["EXPTIME"],
            bc_kms=b,
            header_bc_kms=h.get("ESO QC VRAD BARYCOR"),
            resolving_power=h["SPEC_RES"],
            archive_snr=h["SNR"],
        )
        data = f[1].data
        w, y, e = (np.array(data[t][0], float) for t in ["WAVE", "FLUX_REDUCED", "ERR_REDUCED"])
        ok = np.isfinite(w + y + e) & (e > 0)
        if "QUAL_REDUCED" in data.names:
            ok &= data["QUAL_REDUCED"][0] == 0
        assert np.all(np.diff(w) > 0)
        for lo, hi in [(6700, 7100), (8100, 8500), (8500, 8900), (8900, 9300)]:
            m = ok & (w > lo) & (w < hi)
            rec["snr_" + str(lo)] = np.median(y[m] / e[m]) if m.any() else None
    return rec, (w, np.where(ok, y, np.nan), np.where(ok, e, np.nan))


def collect_raw(cache):
    meta = []
    data = {}
    for k, p in worklist():
        rec, trio = readuv(k, p)
        meta.append(rec)
        data[k] = np.array(trio)
    save("results/uves_products.csv", meta)
    np.savez(cache, **data)


def raw(rebuild=False):
    path = Path("scratch/uv.npz")
    if rebuild or not path.exists():
        collect_raw(path)
    meta = {r["key"]: r for r in read("results/uves_products.csv")}
    return meta, np.load(path)


def uniform(trio, dv=0.8):
    w, y, e = trio
    logw = np.arange(np.log(6500.0), np.log(9460.0), dv / C)
    grid = np.exp(logw)

    def interp(a):
        out = np.interp(grid, w, a, left=np.nan, right=np.nan)
        m = np.searchsorted(w, grid).clip(1, len(w) - 1)
        out[w[m] - w[m - 1] > 0.2] = np.nan
        return out

    return grid, interp(y), interp(e)


def bandpass(trio, dv=0.8, broad=110, sharp=3.0):
    w, y, e = uniform(trio, dv)
    finite = np.isfinite(y + e) & (e > 0)
    a = np.where(finite, y, 0)
    ge = np.where(finite, e, 0)
    sm = lambda x, s: gaussian_filter1d(x, s / dv, mode="nearest")
    coverage = sm(finite.astype(float), broad)
    base = sm(a, broad) / coverage.clip(0.03)
    err = sm(ge, broad) / coverage.clip(0.03)
    ok = finite & (coverage > 0.9) & (e < 2.5 * err)
    scale = np.maximum(abs(base) * 0.22, err)
    imp = np.where(ok, (a - base) / scale.clip(1e-20), 0)
    # Clip impulsive artifacts before smoothing.
    high = sm(np.clip(imp, -6, 6), sharp)
    high[~ok] = 0
    return w, high, ok


# Intervals are air Angstroms, in the observatory frame. Stay away from the
# deep oxygen and water bands in both the target and template.
CLEAN = [(6695, 6830), (7000, 7125), (7390, 7530), (7730, 8040), (8400, 8860)]
SKY = [(8180, 8320), (9270, 9440)]


def pieces(ranges):
    return [
        (a, b, k)
        for k, (lo, hi) in enumerate(ranges)
        for x in [np.linspace(lo, hi, round((hi - lo) / 32) + 1)]
        for a, b in zip(x, x[1:])
    ]


DV = 1.0
MAX = 240
LAG = np.arange(-MAX, MAX + 1) * DV


def per_piece(y, t, oy, ot, w, parts):
    # Correlate fixed target pixels against a template with guard bands on
    # both sides. Changing velocity must not change the support of the fit.
    cc = np.zeros((len(parts), len(LAG)))
    for j, (lo, hi, f) in enumerate(parts):
        i, k = np.searchsorted(w, [lo, hi])
        if i < MAX or k + MAX >= len(w) or k - i < 100:
            continue
        if oy[i:k].mean() < 0.90 or ot[i - MAX : k + MAX].mean() < 0.95:
            continue
        a = y[i:k].copy()
        b = t[i - MAX : k + MAX].copy()
        a -= a.mean()
        b -= b.mean()
        if min(a.std(), b.std()) < 1e-7:
            continue
        # Cross-covariance normalized by empirical rms. The sum of the pieces
        # gives every wavelength interval a comparable voice.
        cc[j] = correlate(a, b, mode="valid", method="fft") / (a.std() * b.std() * len(a))
    return cc


def extract():
    meta, data = raw(True)
    tkeys = [k for k in meta if k not in TEMPLATE]
    assert len(tkeys) == 14
    arrays = {}
    parts = pieces(CLEAN) + pieces(SKY)
    # Preserve a second smoothing scale as a sensitivity check.
    for sig in [2.0, 4.0]:
        tt = {k: bandpass(data[k], DV, broad=70, sharp=sig) for k in meta}
        for star in tkeys:
            w, y, oy = tt[star]
            for tpl in TEMPLATE:
                _, t, ot = tt[tpl]
                arrays[f"{star}_{tpl}_{int(sig)}"] = per_piece(y, t, oy, ot, w, parts).astype(
                    np.float32
                )
    np.savez_compressed("input/uv_correlations.npz", **arrays)
    save("input/uv_metadata.csv", meta.values())


if __name__ == "__main__":
    extract()
