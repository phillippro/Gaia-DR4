"""Independent wavelength check of UVES nights with ESO SkyCalc in air."""

import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

from atmosphere import C, Sky, fit_tau, pixels
from inventory import read, save
from spectra import TEMPLATE, readuv

BANDS = [
    ("B", 685.4, 694.5),
    ("H2O1", 715.6, 733.2),
    ("A", 758.5, 770.1),
    ("H2O2", 812.5, 834.1),
    ("H2O3", 895.5, 902.5),
    ("H2O4", 926.0, 942.0),
]


def atmospheric(files, partial):
    sky = Sky("o")
    ans = []
    for name, p in files:
        cache = Path("scratch", p.stem + "_optical.csv")
        if cache.exists():
            ans += read(cache)
            continue
        meta, (u, x, e) = readuv(name, p)
        u = u / 10.0
        h = fits.getheader(p)
        air = h.get("ESO TEL AIRM START", 1.25)
        width = C / float(meta["resolving_power"]) / 2.355
        out = []
        for band, lo, hi in BANDS:
            sel = (u >= lo) & (u <= hi)
            w = u[sel]
            if len(w) < 200:
                continue
            q = pixels(x[sel], e[sel], ~np.isfinite(x[sel]), smooth=90.0, edge=12)
            if q is None:
                continue
            f, s, ok, snr = q
            if len(w) < 320:
                continue
            r = fit_tau(w, f, s, ok, sky, width=width, air=air, inflate=0.085, degree=0)
            if r is None:
                continue
            b, err, wcor, T, deriv, rms = r
            sig = np.std(T[ok])
            valid = abs(b[0]) < 7.0 and err[0] < 0.88 and sig > 0.025 and rms < 0.44
            out.append(
                dict(
                    key=name,
                    band=band,
                    center=np.mean(w),
                    npix=len(w),
                    snr=snr,
                    depth_scatter=sig,
                    dry=b[3],
                    wet=b[4],
                    shift=b[0],
                    shift_sigma=err[0],
                    resolution_width=width,
                    fit_width=b[5],
                    rms=rms,
                    valid=bool(valid),
                )
            )
        if out:
            save(cache, out)
            ans += out
    return ans


def zeropoints(logs):
    allrows = []
    out = {}
    for k in sorted(set(t["key"] for t in logs)):
        a = [row for row in logs if row["key"] == k and str(row["valid"]) == "True"]
        r = np.array([float(q["shift"]) for q in a])
        sig = np.array([float(q["shift_sigma"]) for q in a])
        if not len(r):
            continue
        # Robust across oxygen and water. Do not trust model formal errors
        # to account for stellar contamination or a spectrograph order jump.
        wt = 1.0 / (0.18 ** 2 + sig ** 2)
        z = np.median(r)
        for _ in range(5):
            iw = wt / (1.0 + ((r - z) / np.hypot(0.45, sig)) ** 2)
            z = np.average(r, weights=iw)
        spread = (np.average((r - z) ** 2, weights=iw)) ** 0.5
        o = [float(q["shift"]) for q in a if q["band"] in ("A", "B")]
        out[k] = dict(
            atm_groups=len(r),
            sky_dv=z,
            sky_err=np.hypot(spread, 1.0 / np.sqrt(iw.sum())),
            sky_range=np.ptp(r),
            oxygen=np.median(o) if o else np.nan,
            oxygen_groups=len(o),
        )
        allrows.append(dict(key=k, **out[k]))
        print(k, len(r), round(z, 3), round(spread, 3), [round(x, 2) for x in r], flush=True)
    return out, allrows


def combine(dest, meta, offsets):
    allrows = []
    for r in read(dest + "uv_multi.csv"):
        k, t = r["key"], r["ref"]
        if k not in offsets or t not in offsets:
            continue
        off = offsets[k]
        base = offsets[t]
        # v(template) contains the empirical difference of telluric centroids
        # with a minus sign. Replace it with the independent wavelength solution.
        no_corr = float(r["v"]) + float(r["air"])
        atm = no_corr + off["sky_dv"] - base["sky_dv"]
        oxy = no_corr + off["oxygen"] - base["oxygen"]
        allrows.append(dict(**r, no_air=no_corr, v_model=atm, v_oxygen=oxy, **off))
    save(dest + "uv_calibrated.csv", allrows)


def main(partial=False):
    dest = "scratch/" if partial else "results/"
    rows = read(dest + "uv_multi_products.csv")
    meta = {r["key"]: r for r in rows}
    files = [(k, Path("raw", "template_" + k + ".fits")) for k in TEMPLATE]
    files += [(k, Path("raw", r["file"])) for k, r in meta.items()]
    # Additional check of the same wavelength bands on GJ 1048 B and 2M1510 B.
    files += [
        (r["key"], Path("raw", r["file"]))
        for r in read("results/uves_products.csv")
        if r["key"] not in TEMPLATE
    ]
    files += [("gj1048", Path("raw/uvextra_gj1048.fits"))]
    logs = atmospheric(files, partial)
    save(dest + "uv_air.csv", logs)
    offsets, summaries = zeropoints(logs)
    save(dest + "uv_zeros.csv", summaries)
    combine(dest, meta, offsets)


if __name__ == "__main__":
    main("--partial" in sys.argv)
