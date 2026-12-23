"""TESS extraction checks for Gaia DR4 5583084926455785728. Uses tess_fetch.py."""

import io
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.special import ndtr
from scipy.stats import median_abs_deviation as mad

from tess_fetch import CUT, fetch

SID = "5583084926455785728"
RA, DEC = 102.0736422, -33.0178583
SECTORS = (6, 7, 33, 34, 87, 108, 109, 110)


def aperture(sec):
    p = fetch(CUT + "astrocut", ra=RA, dec=DEC, x=7, y=7, units="px", sector=sec)
    z = zipfile.ZipFile(io.BytesIO(p.content))
    with fits.open(
        io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith(".fits"))))
    ) as h:
        w = WCS(h[2].header)
        d = h[1].data
        ok = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
        f = d["FLUX"][ok].astype(float)
        t = d["TIME"][ok].astype(float)
        x0, y0 = w.all_world2pix([[RA, DEC]], 0)[0]
        y, x = np.indices(f.shape[1:])
        r = np.hypot(x - x0, y - y0)
        sky0 = np.nanmedian(f, axis=0)
        back = (r > 2.1) & (sky0 < np.nanmedian(sky0))
        sky = np.nanmedian(f[:, back], axis=1)
        nb = pd.read_csv(
            Path(__file__).with_name(f"field{SID[:3]}.csv"), dtype={"source_id": str}
        )
        q = nb.source_id.to_numpy() == SID
        src = w.all_world2pix(nb[["ra", "dec"]].to_numpy(), 0)
        col = nb.bp_rp.fillna(1.2).clip(-0.2, 3.5)
        mag = (
            nb.phot_g_mean_mag
            - 0.00522555 * col**3
            + 0.0891337 * col**2
            - 0.633923 * col
            + 0.0324473
        )

        def psf(a):
            return ndtr((a + 0.5) / 0.80) - ndtr((a - 0.5) / 0.80)

        result = {}
        for size in (3, 5, 9):
            ap = np.argsort(r.ravel())[:size]
            counts = f.reshape(len(f), -1)[:, ap] - sky[:, None]
            raw = counts.sum(1)
            idx = np.isfinite(raw) & (raw > 0)
            rel = raw[idx] / np.median(raw[idx])
            tt = t[idx]
            tx = (1800 if sec <= 26 else 600 if sec <= 55 else 200) / 86400
            sig = mad(np.diff(rel)[np.diff(tt) < 1.5 * tx], scale="normal") / np.sqrt(2)
            xx, yy = x.ravel()[ap], y.ravel()[ap]
            expected = (psf(xx - src[:, 0, None]) * psf(yy - src[:, 1, None])).sum(
                1
            ) * 10 ** (-0.4 * (mag.to_numpy() - 12))
            fraction = expected[q].sum() / expected.sum()
            result[size] = pd.DataFrame(
                {
                    "t": tt,
                    "flux": rel,
                    "err": sig,
                    "sector": sec,
                    "texp": tx,
                    "dilution": fraction,
                    "cx": counts[idx] @ xx / raw[idx],
                    "cy": counts[idx] @ yy / raw[idx],
                    "bkg": sky[idx],
                }
            )
        print(sec, len(tt), flush=True)
        return result


if __name__ == "__main__":
    with ThreadPoolExecutor(5) as pool:
        rows = list(pool.map(aperture, SECTORS))
    for size in (3, 5, 9):
        df = pd.concat([r[size] for r in rows]).sort_values("t")
        df.to_csv(
            f"ap{size}.csv.gz",
            float_format="%.11g",
            index=False,
            compression={"method": "gzip", "compresslevel": 1},
        )
