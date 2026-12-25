"""Cross-check the published location with the second 2005 NACO observing sequence.

Check for peak switching between a full annulus and a narrower annulus at
the expected radius. Both detector angles and the four beams share a visit.
"""
from collections import defaultdict

import numpy as np

from inventory import read, save
from scr_astro import combine, mad, matched, psf_shift, registered, wcs


def main():
    data = defaultdict(list)
    info = {}
    with np.load("input/scr_check_stamps.npz") as f:
        for a in read("input/scr_check_products.csv"):
            if a["instrument"] != "NACO SDI":
                continue
            z, p = registered(f[a["key"]])
            if p["quality"] < 10.0 or p["gauss_error"] > 1.5:
                continue
            label = (int(float(a["posang"])), int(a["band"][-1]))
            data[label].append((z, p))
            info[label] = a
    result = []
    for (angle, beam), group in sorted(data.items()):
        row = info[angle, beam]
        matrix = wcs(row)
        z = combine(group)
        opposite = combine(data[22 - angle, beam])
        n = len(z) // 2
        y, x = np.indices(z.shape) - n
        r = np.hypot(x, y)
        ring = (r > 49) & (r < 86)
        # Normalized coadds retain a unit peak. A companion shifts by ~26 pixels.
        for tag, sub in [("direct", z), ("angle difference", z - opposite)]:
            pix = float(row["pix"])
            j, i, snr, ratio, _ = matched(sub, pix, small=1.65, large=7.0, inner=0.87, outer=1.48)
            b, flux = psf_shift(sub, j, i, max(1.0e-6, mad(sub[ring])), reference=z)
            dx, dy = b - n
            e, m = matrix @ np.array([dx, dy])
            sep = np.hypot(e, m)
            pa = np.rad2deg(np.arctan2(e, m)) % 360.0
            result.append(
                dict(
                    angle=angle,
                    beam=beam,
                    estimator=tag,
                    n=len(group),
                    sep=sep,
                    pa=pa,
                    sep_delta=sep - 1170.0,
                    pa_delta=(pa - 170.2 + 180.0) % 360.0 - 180.0,
                    dx=dx,
                    dy=dy,
                    snr=snr,
                    contrast=ratio,
                    flux=flux,
                )
            )
            print(
                angle,
                beam,
                tag,
                round(sep, 2),
                round(pa, 3),
                round(snr, 1),
                round(ratio, 1),
                flush=True,
            )
    save("results/scr_sdi.csv", result)


if __name__ == "__main__":
    main()
