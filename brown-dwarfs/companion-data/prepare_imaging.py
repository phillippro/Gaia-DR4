"""Build small, auditable sky images from the public calibrated products.

Only this optional step needs the full FITS files. Keep dates, program names,
WCS Jacobians, suitable raw pixel neighborhoods, and the parent file hashes.
"""
import json
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import gaussian_filter

from inventory import save, sha


def peak(im, sigma=0.75):
    sm = gaussian_filter(np.nan_to_num(im), sigma)
    y, x = np.unravel_index(np.argmax(sm), im.shape)
    return x, y


def make():
    images = {}
    header = []
    receipts = []
    for f in sorted(Path("queries").glob("*.json")):
        q = json.loads(f.read_text())
        path = Path(q["path"])
        if (
            not str(path).startswith("scratch/")
            or not path.exists()
            or not path.name.endswith("fits")
        ):
            continue
        if not path.name.startswith(("na26", "n8qt", "jw05765", "hst_11593")):
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            with fits.open(path, memmap=False) as hd:
                h = hd["SCI"].header
                ph = hd[0].header
                a = hd["SCI"].data.astype(float)
                w = WCS(h).celestial
                cd = w.pixel_scale_matrix * 3600000.0
                assert cd.shape == (2, 2) and 36 < np.sqrt(abs(np.linalg.det(cd))) < 140
                begin, end = ph["EXPSTART"], ph["EXPEND"]
                mjd = 0.5 * (begin + end)

                def add(name, array, arm, los, his, n, dx=0, dy=0):
                    images[name] = array.astype(np.float32)
                    header.append(
                        dict(
                            key=name,
                            parent=path.name,
                            instrument=ph["INSTRUME"],
                            band=arm,
                            mjd=mjd,
                            expstart=begin,
                            expend=end,
                            lo_um=los,
                            hi_um=his,
                            slices=n,
                            x0=dx,
                            y0=dy,
                            ee=cd[0, 0],
                            en=cd[0, 1],
                            ne=cd[1, 0],
                            nn=cd[1, 1],
                        )
                    )

                key = q["key"]
                record = dict(
                    parent=path.name,
                    url=q["url"],
                    sha256=sha(path),
                    bytes=path.stat().st_size,
                    mjd=mjd,
                    target=ph.get("TARGNAME", ""),
                    version=ph.get("CAL_VER", ""),
                    instrument=ph["INSTRUME"],
                    program=ph.get("PROGRAM", ph.get("PROPOSID", "")),
                )
                receipts.append(record)
                if a.ndim == 3:
                    assert ph["TARGNAME"].strip() == "* eps Ind B"
                    assert h["CUNIT3"] == "um"
                    wave = h["CRVAL3"] + (np.arange(len(a)) + 1 - h["CRPIX3"]) * h["CDELT3"]
                    good = np.isfinite(a)
                    if "DQ" in hd:
                        good &= hd["DQ"].data & 1 == 0
                    a[~good] = np.nan
                    counts = np.sum(good, axis=(1, 2))
                    # Median over spectral blocks reduces resampling oscillations and cosmic rays.
                    # Treating channels as independent positions would overstate precision.
                    for i, ix in enumerate(
                        np.array_split(np.arange(len(a)), 18 if ph["INSTRUME"] == "NIRSPEC" else 9)
                    ):
                        ix = ix[counts[ix] > 0.45 * counts.max()]
                        if len(ix) < 30:
                            continue
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore", RuntimeWarning)
                            block = np.nanmedian(a[ix], axis=0)
                            block[np.sum(good[ix], axis=0) < len(ix) * 0.55] = np.nan
                        add(
                            key + "_" + str(i).zfill(2),
                            block,
                            ph.get("GRATING", ph.get("BAND", "MIRI")),
                            wave[ix[0]],
                            wave[ix[-1]],
                            len(ix),
                        )
                    continue
                assert ph["INSTRUME"] in ("NICMOS", "ACS")
                if ph["INSTRUME"] == "ACS":
                    # Propagate approximate coordinates independently of the fitted separation
                    # to test whether the moving pair lies on the subarray.
                    dt = (mjd - 51544.5) / 365.25 - 17.5
                    sky = [
                        331.0795 + 3.989 * dt / 3600 / np.cos(np.deg2rad(-56.795)),
                        -56.79494 - 2.503 * dt / 3600,
                    ]
                    u, v = w.all_world2pix([sky], 0)[0]
                    record.update(
                        propagated_x=u, propagated_y=v, shape_x=a.shape[1], shape_y=a.shape[0]
                    )
                    if u < -50 or v < -50 or u > a.shape[1] + 50 or v > a.shape[0] + 50:
                        record.update(status="outside subarray")
                        continue
                    y, x = np.indices(a.shape)
                    mx, my = peak(np.where(np.hypot(x - u, y - v) < 65, a, 0))
                    x0, y0 = mx - 30, my - 30
                else:
                    # Both NIC1 visits in 2004 and the revisit in 2008 have typical dithers
                    # much smaller than the approximately 10 arcsec frame.
                    y, x = np.indices(a.shape)
                    mx, my = peak(
                        np.where(
                            np.hypot(x - a.shape[1] / 2, y - a.shape[0] / 2) < 0.39 * min(a.shape),
                            a,
                            0,
                        ),
                        1.0,
                    )
                    x0, y0 = mx - 34, my - 34
                size = 61 if ph["INSTRUME"] == "ACS" else 69
                record.update(
                    primary_ra=w.all_pix2world([[mx, my]], 0)[0, 0],
                    primary_dec=w.all_pix2world([[mx, my]], 0)[0, 1],
                )
                add(
                    key,
                    a[y0 : y0 + size, x0 : x0 + size],
                    ph.get("FILTER", ph.get("FILTER2")),
                    None,
                    None,
                    1,
                    x0,
                    y0,
                )
    save("input/image_blocks.csv", header)
    save("input/image_products.csv", receipts)
    np.savez_compressed("input/image_blocks.npz", **images)
    print(len(receipts), "calibrated products;", len(images), "images / bands")


if __name__ == "__main__":
    make()
