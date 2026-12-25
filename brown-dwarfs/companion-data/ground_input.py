"""Extract detector coordinates for ground images. Raw frames optional after this step."""
import io
import subprocess
from pathlib import Path

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, maximum_filter, median_filter
from scipy.optimize import least_squares

from inventory import read, save, sha


def images():
    return sorted(
        [
            *Path("scratch").glob("sofi_*.fits"),
            *Path("scratch").glob("naco_*T??????.fits"),
            Path("raw/gmos_2004.fits"),
            *Path("scratch").glob("ao_*.fits"),
        ]
    )


def getframe(p):
    cp = p.with_suffix(".mean.fits")
    if cp.exists() and p.name.startswith("naco_"):
        d, h = fits.getdata(cp, header=True)
        return h, d.astype(float)
    data = p.read_bytes()
    if not data.startswith(b"SIMPLE"):
        data = subprocess.run(
            ["gzip", "-dc"], input=data, stdout=subprocess.PIPE, check=True
        ).stdout
    with fits.open(io.BytesIO(data)) as f:
        h = f[0].header
        if p.name.startswith("gmos"):
            h.update(f[1].header)
            a = f[1].data[:, :1024].astype(float)
        elif f[0].data.ndim == 3:
            d = f[0].data
            print(
                p,
                d.shape,
                "frames quantiles 0, 1, last",
                np.percentile(d[[0, 1, -1]], (1, 50, 99, 99.99), axis=(1, 2)).T,
            )
            a = d[:-1].mean(axis=0)
            fits.writeto(cp, a.astype("f4"), h, overwrite=True, output_verify="silentfix")
        else:
            a = f[0].data.astype(float)
    return h, a


def mad(v):
    return 1.4826 * np.median(abs(v - np.median(v)))


def candidates(frame, inst):
    widths = dict(ao=2, naco=3.6, gmos=2.3, sofi=1.1)
    width = widths[inst]
    # Limit hot pixels during detection only. Fit original values robustly.
    f = median_filter(frame.astype("f4"), 3)
    if inst == "naco":
        f -= np.median(f, axis=1)[:, None]
        f -= np.median(f, axis=0)[None, :]
    g = gaussian_filter(f, width) - gaussian_filter(f, width * 3.8)
    e = mad(g[::2, ::2])
    rad = dict(ao=12, naco=19, gmos=10, sofi=6)[inst]
    bi = rad + 1
    g[:bi] = g[-bi:] = 0
    g[:, :bi] = g[:, -bi:] = 0
    y, x = np.where((g > 4.7 * e) & (maximum_filter(g, rad * 2 - 1) == g))
    top = np.argsort(-g[y, x])[: dict(ao=8, naco=90, gmos=365, sofi=180)[inst]]
    return [(x[i], y[i], g[y[i], x[i]] / e) for i in top]


def center(frame, inst, x, y, detection, sat=57000):
    rad = dict(ao=12, naco=19, gmos=10, sofi=6)[inst]
    im = frame[y - rad : y + rad + 1, x - rad : x + rad + 1]
    yy, xx = np.indices(im.shape) - rad
    r = np.hypot(xx, yy)
    back = im[r >= rad * 0.84]
    bg = np.median(back)
    scatter = max(mad(back), 0.1)
    peak = np.percentile(im[r <= 3], 88) - bg
    if peak < 2.0 * scatter:
        return
    z = (im - bg) / peak
    selected = (r <= rad) & (z < 2)
    if inst == "gmos":
        selected &= im < sat
    elif inst == "sofi":
        selected &= im < 18000
    elif inst == "naco":
        selected &= (im < 3500) & (im > 0)
    if selected.sum() < 25 or not np.any(z[selected] > 0.15):
        return
    X, Y, Z = (q[selected] for q in [xx, yy, z])
    width = dict(ao=2.8, naco=5.0, gmos=2.2, sofi=1.4)[inst]

    def resid(p, model=False):
        a, b, h, s, t, c, u, v, eta = p
        dx = (X - a) / s
        dy = (Y - b) / t
        m2 = dx ** 2 + dy ** 2 + 2 * c * dx * dy
        amp = h * (1.0 + m2 * 0.2) ** -2.5
        fun = Z - amp - u - v * X / rad - eta * Y / rad
        if not model:
            return fun
        fac = amp / (1.0 + m2 * 0.2)
        return -np.stack(
            [
                fac * (dx + c * dy) / s,
                fac * (dy + c * dx) / t,
                amp / h,
                fac * dx * (dx + c * dy) / s,
                fac * dy * (dy + c * dx) / t,
                -fac * dx * dy,
                np.ones_like(Z),
                X / rad,
                Y / rad,
            ],
            1,
        )

    p0 = [0.0, 0.0, 1.0, width, width, 0, 0, 0, 0]
    fl = max(scatter / peak, 0.025)
    lim = rad * 0.75
    res = least_squares(
        resid,
        p0,
        jac=lambda p: resid(p, True),
        loss="soft_l1",
        f_scale=fl,
        bounds=(
            [-lim, -lim, 0.1, 0.5, 0.5, -0.72, -1, -1, -1],
            [lim, lim, 6.0, rad * 0.95, rad * 0.95, 0.72, 1, 1, 1],
        ),
        max_nfev=24,
        ftol=2.0e-6,
    )
    a, b, h, s, t, c, u, v, eta = res.x
    # Weakly apodized independent center-of-light check
    w0 = max(0.8, min(np.sqrt(s * t) * 1.45, rad * 0.52))
    dx, dy = a, b
    for _ in range(5):
        w = np.exp(-((X - dx) ** 2 + (Y - dy) ** 2) / (2 * w0 ** 2)) * np.clip(
            Z - u - v * X / rad - eta * Y / rad, -2 * fl, 1.25 * h
        )
        if w.sum() <= 0:
            return
        dx, dy = X @ w / w.sum(), Y @ w / w.sum()
    return dict(
        x=x + a,
        y=y + b,
        mx=x + dx,
        my=y + dy,
        sig_x=s,
        sig_y=t,
        corr=c,
        height=peak * h,
        bg=bg + u * peak,
        peak_snr=h * peak / scatter,
        det_snr=detection,
        resid=mad(res.fun) / h,
        rate_max=im.max(),
        ncensored=np.sum((r <= rad) & ~selected),
        success=int(res.success),
    )


def measure(p):
    inst = p.name.split("_")[0]
    h, d = getframe(p)
    fields = dict(
        frame=p.stem,
        instrument=inst,
        mjd=h["MJD-OBS"],
        name=h["OBJECT"],
        height=d.shape[0],
        width=d.shape[1],
        ra=h["CRVAL1"],
        dec=h["CRVAL2"],
        crpix1=h["CRPIX1"],
        crpix2=h["CRPIX2"],
        cd11=h.get("CD1_1", h.get("CDELT1")),
        cd12=h.get("CD1_2", 0),
        cd21=h.get("CD2_1", 0),
        cd22=h.get("CD2_2", h.get("CDELT2")),
        rotation=h.get("ROTPOSN"),
        instangle=h.get("INSTANGL"),
        parang=h.get("PARANG"),
        alt=h.get("EL"),
        airmass=h.get("AIRMASS", h.get("ESO TEL AIRM START")),
        band=h.get(
            "FILTER", h.get("FILTER2", h.get("ESO INS FILT1 NAME", h.get("ESO INS OPTI6 NAME")))
        ),
        sha256=sha(p),
    )
    stars = []
    for x, y, snr in candidates(d, inst):
        m = center(d, inst, x, y, snr)
        if m:
            if inst == "gmos" and m["ncensored"] > 0:
                # Censored pixels make a light centroid unsuitable. Fit the outer wings
                # with a lower saturation threshold to check the center instead.
                alt = center(d, inst, x, y, snr, 35000)
                if alt:
                    m.update(mx=alt["x"], my=alt["y"])
            stars.append(dict(frame=p.stem, **m))
    return fields, stars


def main():
    import json

    dirs = Path("scratch") / "ground"
    dirs.mkdir(exist_ok=True)
    frames = []
    stars = []
    for p in images():
        f = dirs / (p.stem + ".json")
        if not f.exists() or (
            p.stem == "gmos_2004" and "wings" not in json.loads(f.read_text())[0]
        ):
            z = measure(p)
            z[0]["wings"] = True
            f.write_text(json.dumps(z, default=float))
        fields, rows = json.loads(f.read_text())
        fields.pop("wings", None)
        if fields["instrument"] == "naco":
            tab = read("raw/es_004_science.csv")
            doc = min(tab, key=lambda x: abs(float(fields["mjd"]) - float(x["mjd_obs"])))
            assert abs(float(fields["mjd"]) - float(doc["mjd_obs"])) < 0.0001
            fields["band"] = doc["filter_path"]
            fields["exptime_s"] = doc["exposure"]
        frames.append(fields)
        stars.extend(rows)
        print(
            p.name,
            len(rows),
            fields["band"],
            [(round(m["x"]), round(m["y"]), round(m["peak_snr"])) for m in rows[:4]],
            flush=True,
        )
    save("input/ground_frames.csv", frames)
    save("input/ground_detections.csv", stars)


if __name__ == "__main__":
    main()
