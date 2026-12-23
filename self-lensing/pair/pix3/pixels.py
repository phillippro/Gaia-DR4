"""Download validated 7x7 cutouts and reconstruct five-nearest-pixel apertures.

From this directory use python pixels.py. A CSV of observation, sector, quality
and SHA-256 information is written to pixel_manifest.csv. The data server may
change reductions. Keep a manifest snapshot for archival consistency.
"""

import concurrent.futures
import hashlib
import io
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr
from scipy.stats import median_abs_deviation as mad

DIR = Path(__file__).resolve().parent
CACHE = DIR / "raw"
URL = "https://mast.stsci.edu/tesscut/api/v0.1/"
A = "A"
B = "B"
TARGETS = {
    A: (
        "668547707285277440",
        63082902,
        117.9904814,
        18.1263764,
        [44, 45, 46, 71, 72, 1751],
    ),
    B: (
        "5583084926455785728",
        52869343,
        102.0736422,
        -33.0178583,
        [6, 7, 33, 34, 87, 108, 109, 110],
    ),
}


def ask(path, **kwargs):
    for i in range(3):
        try:
            resp = requests.get(URL + path, params=kwargs, timeout=70)
            resp.raise_for_status()
            return resp
        except requests.RequestException:
            if i == 2:
                raise
            time.sleep(2**i)


def file(key, s):
    return CACHE / f"{key}_{s:04d}.fits"


def coverage(key):
    sid, tic, ra, dec, _nominal = TARGETS[key]
    r = ask("sector", ra=ra, dec=dec)
    actual = pd.DataFrame(r.json()["results"])
    actual["sector"] = actual.sector.astype(int)
    actual["source_id"] = sid
    actual["tic"] = tic
    actual["target"] = key
    actual["ra"] = ra
    actual["dec"] = dec
    actual["query"] = r.url
    print(key, list(actual.sector), flush=True)
    return actual


def obtain(r):
    key = r.target
    s = r.sector
    dest = file(key, s)
    if not dest.exists():
        resp = ask("astrocut", ra=r.ra, dec=r.dec, x=7, y=7, units="px", sector=int(s))
        z = zipfile.ZipFile(io.BytesIO(resp.content))
        fn = next(f for f in z.namelist() if f.endswith(".fits"))
        body = z.read(fn)
        with fits.open(io.BytesIO(body)) as h:
            if int(h[0].header["SECTOR"]) != s or h[1].data["FLUX"].shape[1:] != (7, 7):
                raise ValueError("unexpected target sector or shape")
        dest.write_bytes(body)
    print(key, s, dest.stat().st_size, flush=True)
    return str(dest)


def download():
    CACHE.mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        cov = pd.concat(pool.map(coverage, TARGETS)).sort_values(["target", "sector"])
        cov.to_csv(DIR / "mast_coverage.csv", index=False)
        list(pool.map(obtain, cov.itertuples()))
    return cov


PUBLISHED = {"A": (10.2985747, 3271.875553, 2.0), "B": (16.618589, 3679.654413, 3.35)}


def field(key):
    sid, _tic, _ra, dec, _ = TARGETS[key]
    g = pd.read_csv(DIR / f"field_{key}.csv", dtype={"source_id": str})
    c = g.bp_rp.fillna(1.2).clip(-0.2, 3.5)
    g["Tproxy"] = (
        g.phot_g_mean_mag
        - 0.00522555 * c**3
        + 0.0891337 * c**2
        - 0.633923 * c
        + 0.0324473
    )
    ref = g[g.source_id == sid].iloc[0]
    g["east"] = (g.ra - ref.ra) * 3600 * np.cos(np.deg2rad(dec))
    g["north"] = (g.dec - ref.dec) * 3600
    g["separation"] = np.hypot(g.east, g.north)
    g["relative_flux"] = 10 ** (-0.4 * (g.Tproxy - ref.Tproxy))
    return g.sort_values("separation").reset_index(drop=True)


def prf(x, y, sx, sy, wing=0.10):
    """Pixel-integrated axis-aligned Gaussian core plus broad halo."""
    yy, xx = np.indices((7, 7), dtype=float)
    dx = xx.ravel() - np.asarray(x)[..., None]
    dy = yy.ravel() - np.asarray(y)[..., None]

    def cdf(d, w):
        return ndtr((d + 0.5) / w) - ndtr((d - 0.5) / w)

    return (1 - wing) * cdf(dx, sx) * cdf(dy, sy) + wing * cdf(dx, 1.25) * cdf(dy, 1.25)


class Stamp:
    def __init__(self, key, s):
        self.key, self.s = key, s
        sid, tic, ra, dec, _ = TARGETS[key]
        self.field = field(key)
        self.p, self.t0, self.duration = PUBLISHED[key]
        self.h = self.duration / 24
        fn = file(key, s)
        with fits.open(fn) as h:
            d = h[1].data
            if (
                int(h[0].header["SECTOR"]) != s
                or h[1].header["TIMESYS"] != "TDB"
                or h[1].header["BJDREFI"] != 2457000
            ):
                raise ValueError(f"invalid hdu {fn}")
            wcs = WCS(h[2].header)
            self.grid = wcs
            ok = (
                (d["QUALITY"] == 0)
                & np.isfinite(d["TIME"])
                & np.isfinite(d["FLUX"]).all(axis=(1, 2))
            )
            t = d["TIME"][ok].astype(float)
            f = d["FLUX"][ok].astype(float).reshape(len(t), -1)
            self.texp = (1800 if s <= 26 else 600 if s <= 55 else 200) / 86400
            self.man = {
                "target": key,
                "source_id": sid,
                "tic": tic,
                "ra": ra,
                "dec": dec,
                "sector": s,
                "camera": h[0].header["CAMERA"],
                "ccd": h[0].header["CCD"],
                "n_all": len(d),
                "n_quality0": len(t),
                "nominal_seconds": self.texp * 86400,
                "filename": fn.name,
                "bytes": fn.stat().st_size,
            }
        self.xy0 = wcs.all_world2pix([[ra, dec]], 0)[0]
        self.inv_cd = np.linalg.inv(wcs.pixel_scale_matrix * 3600)
        self.voff = self.field[["east", "north"]].to_numpy() @ self.inv_cd.T
        y, x = np.indices((7, 7))
        self.x = x = x.ravel()
        self.y = y = y.ravel()
        r = np.hypot(x - self.xy0[0], y - self.xy0[1])
        self.ap = ap = np.argsort(r)[:5]
        self.med = med = np.nanmedian(f, axis=0)
        self.back = back = (r > 2.1) & (med < np.median(med))
        sky = np.median(f[:, back], axis=1)
        c = f[:, ap] - sky[:, None]
        flux = c.sum(1)
        good = np.isfinite(flux) & (flux > 0)
        self.t = t[good]
        self.f = f[good]
        self.sky = sky[good]
        self.amplitude = np.median(flux[good])
        self.flux = flux[good] / self.amplitude
        self.cx = c[good] @ x[ap] / flux[good]
        self.cy = c[good] @ y[ap] / flux[good]
        pos = wcs.all_world2pix(self.field[["ra", "dec"]].to_numpy(), 0)
        exp = (
            prf(pos[:, 0], pos[:, 1], 0.8, 0.8, 0)[:, ap].sum(1)
            * self.field.relative_flux.to_numpy()
        )
        self.dilution = exp[0] / exp.sum()
        self.scatter = mad(
            np.diff(self.flux)[np.diff(self.t) < 1.5 * self.texp], scale="normal"
        ) / np.sqrt(2)
        self.man.update(
            n_valid=len(self.t),
            t_start=self.t.min(),
            t_end=self.t.max(),
            dilution=self.dilution,
            x=self.xy0[0],
            y=self.xy0[1],
            raw_median=self.amplitude,
            flux_err=self.scatter,
            n_clipped=int((~good).sum()),
        )
        self.man["sha256_t_and_pixels"] = hashlib.sha256(
            self.t.astype("<f8").tobytes() + self.f.astype("<f4").tobytes()
        ).hexdigest()

    def curve(self):
        return pd.DataFrame(
            {
                "t": self.t,
                "flux": self.flux,
                "err": self.scatter,
                "sector": self.s,
                "texp": self.texp,
                "dilution": self.dilution,
                "cx": self.cx,
                "cy": self.cy,
                "bkg": self.sky,
            }
        )

    def fit_prf(self):
        """Register the field by fitting the focal-plane median and positions of Gaia sources."""
        from scipy.optimize import least_squares

        bg = np.median(self.med[self.back])
        ratio = self.field.relative_flux.to_numpy()
        keep = (ratio > 0.012) & (self.field.separation.to_numpy() < 100)
        shifts = self.voff[keep]
        r = ratio[keep]
        dx, dy = self.x - 3, self.y - 3

        def model(v):
            flux, x, y, sx, sy, halo, b, bx, by, *delta = v
            xx, yy = (shifts + np.array([x, y])).T
            coeff = r * np.exp(np.r_[0.0, delta])
            return flux * (coeff @ prf(xx, yy, sx, sy, halo)) + b + bx * dx + by * dy

        def resid(v):
            weights = 0.9 + np.sqrt(np.maximum(self.med - bg, 0)) / 6
            return np.r_[(model(v) - self.med) / weights, np.array(v[9:]) / 0.32]

        ini = np.r_[
            self.amplitude * 1.4,
            self.xy0,
            0.55,
            0.55,
            0.12,
            bg,
            0,
            0,
            np.zeros(len(r) - 1),
        ]
        lo = np.r_[
            self.amplitude * 0.7,
            self.xy0 - 0.45,
            0.28,
            0.28,
            0.01,
            bg - 100,
            -15,
            -15,
            np.full(len(r) - 1, -1.1),
        ]
        hi = np.r_[
            self.amplitude * 2.4,
            self.xy0 + 0.45,
            0.95,
            0.95,
            0.42,
            bg + 100,
            15,
            15,
            np.full(len(r) - 1, 1.1),
        ]
        fit = least_squares(
            resid, ini, bounds=(lo, hi), loss="soft_l1", f_scale=5, max_nfev=140
        )
        v = fit.x
        if not fit.success:
            raise ValueError(f"PRF failed {self.s}")
        self.center = v[1:3]
        self.width = v[3:5]
        self.halo = v[5]
        self.model = model(v)
        self.core0 = prf(*self.center, *self.width, self.halo)
        self.scale = self.dilution * self.amplitude / self.core0[self.ap].sum()
        self.man.update(
            xfit=v[1],
            yfit=v[2],
            sig_x=v[3],
            sig_y=v[4],
            halo=v[5],
            rate_star=self.scale,
            prf_focal_rms=np.std(self.model - self.med),
            ast_offset_as=np.linalg.norm(
                np.linalg.solve(self.inv_cd, self.center - self.xy0)
            ),
        )

    def templates(self, offsets, scale=1.0, center=None):
        xy = self.center if center is None else center
        xx, yy = (np.atleast_2d(offsets) @ self.inv_cd.T + xy).T
        return prf(xx, yy, *(self.width * scale), self.halo) * self.scale * 1e-6


def reduce(cov):
    rows = []
    out = DIR / "lightcurves"
    out.mkdir(exist_ok=True)
    for key, g in cov.groupby("target"):
        curves = []
        for s in g.sector:
            a = Stamp(key, int(s))
            a.fit_prf()
            curves.append(a.curve())
            rows.append(a.man)
            print(
                a.key,
                a.s,
                len(a.t),
                a.center,
                a.width,
                round(a.halo, 3),
                round(a.man["ast_offset_as"], 3),
                flush=True,
            )
        pd.concat(curves).sort_values("t").to_csv(
            out / f"{key}.csv.gz",
            index=False,
            float_format="%.11g",
            compression={"method": "gzip", "compresslevel": 1},
        )
    pd.DataFrame(rows).to_csv(DIR / "pixel_manifest.csv", index=False)


if __name__ == "__main__":
    import argparse

    arg = argparse.ArgumentParser(description=__doc__)
    group = arg.add_mutually_exclusive_group()
    group.add_argument(
        "--offline",
        action="store_true",
        help="Use cached cutouts and the saved sector list",
    )
    group.add_argument(
        "--snapshot",
        action="store_true",
        help="Download only listed cutouts and validate against archived pixel hashes",
    )
    args = arg.parse_args()
    if args.snapshot or args.offline:
        cov = pd.read_csv(DIR / "mast_coverage.csv")
        if args.snapshot:
            CACHE.mkdir(exist_ok=True)
            with concurrent.futures.ThreadPoolExecutor(5) as pool:
                list(pool.map(obtain, cov.itertuples()))
        archived = pd.read_csv(DIR / "pixel_manifest.csv")
        expected = archived.set_index(
            ["target", "sector"]
        ).sha256_t_and_pixels.to_dict()
        actual = {
            (r.target, int(r.sector)): Stamp(r.target, int(r.sector)).man[
                "sha256_t_and_pixels"
            ]
            for r in cov.itertuples()
        }
        if expected != actual:
            raise ValueError(
                "The selected pixels differ from the saved manifest. Check MAST reprocessing, quality masks and coverage before proceeding."
            )
    else:
        cov = download()
    reduce(cov)
