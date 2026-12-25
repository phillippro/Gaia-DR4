"""Check for additional z/i positions in SkyMapper DR4 near slow candidates."""
from collections import defaultdict
from datetime import datetime

import numpy as np
from astropy.time import Time

from inventory import FOCUS, read, save
from orbits import YR
from queries import catalog
from vframes import parallax


def run():
    g = catalog()
    m = []
    out = []
    for j in [2, 4, 5]:
        s = FOCUS[j]
        other = g[s]["links"]
        rows = read("raw/sm_detections_%s.csv" % j)
        t = Time([datetime.strptime(r["image_id"][:14], "%Y%m%d%H%M%S") for r in rows], scale="utc")
        offsets = {}
        for src in [s, other]:
            r = g[src]
            a, b, plx, x, y = [float(r[k]) for k in ["ra", "dec", "parallax", "pmra", "pmdec"]]
            dt, e, n = parallax(t.mjd, a, b)
            xx = (
                (np.array([float(q["ra_img"]) for q in rows]) - a) * 3.6e6 * np.cos(np.deg2rad(b))
                - x * dt / YR
                - plx * e
            )
            yy = (
                (np.array([float(q["decl_img"]) for q in rows]) - b) * 3.6e6 - y * dt / YR - plx * n
            )
            offsets[src] = np.c_[xx, yy]
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            src = min(offsets, key=lambda k: np.linalg.norm(offsets[k][i]))
            x, y = offsets[src][i]
            entry = dict(
                source_id=src,
                target=s,
                mjd=t.mjd[i],
                east=x,
                north=y,
                separation_mas=np.hypot(x, y),
                inside=int(np.hypot(x, y) < 750.0),
                **r
            )
            m.append(entry)
            if entry["inside"] and int(r["flags"]) == 0:
                groups[src, r["filter"]].append(entry)
        for (src, band), items in groups.items():
            days = len({int(a["mjd"]) for a in items})
            sigma = None
            if days >= 3:
                v = np.array([[a["east"], a["north"]] for a in items])
                u = np.array([a["mjd"] for a in items])
                X = np.c_[np.ones(len(u)), u - u.mean()]
                sigma = np.sqrt(np.mean((v - X @ np.linalg.lstsq(X, v, rcond=None)[0]) ** 2))
            out.append(
                dict(
                    source_id=src,
                    role="target" if src == s else "primary",
                    band=band,
                    n=len(items),
                    nights=days,
                    rms_linear_mas=sigma,
                    decision="screen only, no orbit weight",
                )
            )
    save("results/skymapper.csv", m)
    save("results/skymapper_groups.csv", out)


if __name__ == "__main__":
    run()
