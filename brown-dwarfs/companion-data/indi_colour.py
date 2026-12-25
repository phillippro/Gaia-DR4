"""Estimate chromatic displacement from resolved JWST spectra, passband and SkyCalc.

The NIRSpec extraction is only used for the differential refraction correction.
Compact per-wavelength flux proxies are sufficient for the offline repeat.
"""
import argparse
import warnings
from pathlib import Path

import erfa
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

from atmosphere import parse
from inventory import read, save, sha

RAD = np.rad2deg(1.0) * 3.6e6
APERTURES = (1.6, 2.2, 2.8)
DEST = Path("input/indi_jcolour.npz")


def prepare():
    key = "jwst_nirspec_g140h_f100lp"
    rows = [
        r
        for r in read("results/image_measures.csv")
        if r["key"].startswith(key) and r["status"] == "use"
    ]
    xy = np.median([[float(r[q]) for q in ("xa", "ya", "xb", "yb")] for r in rows], axis=0).reshape(
        2, 2
    )
    p = Path("scratch", rows[0]["parent"])
    with fits.open(p) as h:
        image = h["SCI"].data.astype(float)
        header = h["SCI"].header
        assert header["BUNIT"] == "MJy/sr" and header["CUNIT3"] == "um"
        wave = header["CRVAL3"] + (np.arange(len(image)) + 1 - header["CRPIX3"]) * header["CDELT3"]
        image[(h["DQ"].data & 1) > 0] = np.nan
    y, x = np.indices(image.shape[1:])
    distance = np.stack([np.hypot(x - a, y - b) for a, b in xy])
    # Use pixels clear of the other source for the local sky.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        bg = np.nanmedian(
            image[:, (distance.min(axis=0) > 4.0) & (distance.min(axis=0) < 8.0)], axis=1
        )
    out = []
    for ap in APERTURES:
        values = []
        for sep in distance:
            keep = sep <= ap
            pix = image[:, keep] - bg[:, None]
            flux = np.nansum(pix, axis=1)
            flux[np.sum(np.isfinite(pix), axis=1) < 0.9 * keep.sum()] = np.nan
            values.append(flux)
        out.append(values)
    np.savez_compressed(
        DEST, flux=np.asarray(out), wave=wave, centres=xy, source=p.name, sha=sha(p)
    )
    print("JWST G140H", p.name, xy)


SKY_MODEL = Path("input/indi_atmosphere.npz")


def sky_terms():
    """Combine dry and water optical depths from the four ESO SkyCalc responses."""
    yy, jj = parse("y"), parse("j")
    w, dry, wet = np.vstack([yy, jj]).T
    use = np.r_[yy[:, 0] < 1143.0, np.ones(len(jj), dtype=bool)]
    w = w[use] / 1000.0
    assert np.all(np.diff(w) > 0.0)
    return w, dry[use], wet[use]


def save_atmosphere():
    w, dry, wet = sky_terms()
    keep = (w >= 1.04) & (w < 1.46)
    np.savez_compressed(SKY_MODEL, wave_um=w[keep], dry=dry[keep], wet=wet[keep])


def atmosphere(water):
    if SKY_MODEL.is_file():
        with np.load(SKY_MODEL, allow_pickle=False) as z:
            w, dry, wet = z["wave_um"], z["dry"], z["wet"]
    else:
        w, dry, wet = sky_terms()
    return w, np.maximum(0.0, (dry + water * wet) / 1.05)


def calculate():
    with np.load(DEST) as z:
        wave = z["wave"]
        flux = z["flux"]
    lam, throughput = np.loadtxt("raw/ibcal_filter.dat").T
    assert 1.04 == lam.min() and lam.max() == 1.46
    # Exclude the extreme red tail beyond 1.41 where the J-band sky model ends.
    # Bracket the potential leak by alternatively treating this interval as transparent.
    rows = []
    spectra = []
    for water in (0.5, 2.0, 5.0):
        w, tau = atmosphere(water)
        valid = (w >= lam.min()) & (w < lam.max())
        w, tau = w[valid], tau[valid]
        for extension in (False, True):
            if extension and water != 2.0:
                continue
            l = w
            trans = tau
            if extension:
                extra = np.arange(w[-1] + w[-1] - w[-2], 1.46, w[-1] - w[-2])
                l = np.r_[w, extra]
                trans = np.r_[tau, np.zeros(len(extra))]
            filt = np.interp(l, lam, throughput)
            for air in (1.05, 1.25, 1.6):
                atmosphere_weight = np.exp(-air * trans)
                for i, ap in enumerate(APERTURES):
                    prop = []
                    for k in (0, 1):
                        f = flux[i, k].copy()
                        good = np.isfinite(f) & (wave > 1.0) & (wave < 1.5)
                        assert np.sum(good) > 1500
                        interp = np.interp(wave, wave[good], f[good])
                        baseline = median_filter(interp, size=7)
                        # Only remove isolated, very large positive spectral outliers.
                        diff = interp - baseline
                        typical = np.median(abs(diff[good]))
                        bad = abs(diff) > np.maximum(12.0 * typical, 0.55 * abs(baseline))
                        interp[bad] = baseline[bad]
                        F = np.maximum(0.0, np.interp(l, wave, interp))
                        # Input is per unit frequency. Photon weights in d lambda are F_nu/lambda.
                        weight = F / l * np.gradient(l) * filt * atmosphere_weight
                        weight = weight / weight.sum()
                        a, b = erfa.refco(743.0, 10.0, 0.2, l)
                        prop.append((l @ weight, a @ weight, b @ weight))
                        if air == 1.25 and ap == 2.2 and water == 2.0 and not extension:
                            assert len(spectra) == k
                            spectra.append(interp)
                    (la, aa, ba), (lb, ab, bb) = prop
                    rows.append(
                        dict(
                            aperture_pix=ap,
                            pwv_mm=water,
                            airmass=air,
                            transparent_tail=extension,
                            ba_um=la,
                            bb_um=lb,
                            ba_a=aa,
                            bb_a=ab,
                            ba_b=ba,
                            bb_b=bb,
                            diff_a_mas=(ab - aa) * RAD,
                            diff_b_mas=(bb - ba) * RAD,
                            diff_at_45_mas=(ab - aa + bb - ba) * RAD,
                        )
                    )
    save("results/indi_refraction.csv", rows)
    save(
        "results/indi_jcolour.csv",
        [
            dict(um=w, ba=aa, bb=bb, transmission=np.interp(w, lam, throughput))
            for w, aa, bb in zip(wave, *spectra)
            if 1.04 <= w <= 1.46
        ],
    )
    coef = [r["diff_at_45_mas"] for r in rows]
    print(len(rows), np.min(coef), np.median(coef), np.max(coef))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--prepare-atmosphere", action="store_true",
                    help="Rebuild the compact J-band optical depths from SkyCalc FITS files")
    args = ap.parse_args()
    if args.prepare_atmosphere:
        save_atmosphere()
    if args.prepare:
        prepare()
    calculate()
