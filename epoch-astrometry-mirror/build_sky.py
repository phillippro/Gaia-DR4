"""Rebuild the static ICRS Mollweide geometry. Runtime does not require healpy."""

import csv
import json
import math
from pathlib import Path

import healpy as hp
import numpy as np

BASE = Path(__file__).resolve().parent


def project(lon, lat):
    if abs(lat) >= 89.999999:
        return [500, 0 if lat > 0 else 500]
    t = math.radians(lat)
    target = math.pi * math.sin(t)
    for _ in range(20):
        d = (2 * t + math.sin(2 * t) - target) / (2 + 2 * math.cos(2 * t))
        t -= d
        if abs(d) < 1e-12:
            break
    return [
        round(500 - 500 * (lon / 180) * math.cos(t), 3),
        round(250 - 250 * math.sin(t), 3),
    ]


def clip(poly, sign):
    # Clip in longitude before projection so antimeridian regions form two paths.
    out = []
    for (x, y), (u, v) in zip(poly[-1:] + poly[:-1], poly):
        if (sign * x > 180) != (sign * u > 180):
            out.append((180 * sign, y + (v - y) * (180 * sign - x) / (u - x)))
        if sign * u <= 180:
            out.append((u, v))
    return out


def outline(n, pix, center):
    corners = hp.boundaries(n, pix, step=max(4, 128 // n), nest=True)
    ra, dec = hp.vec2ang(corners.T, lonlat=True)
    lon = (ra - center + 180) % 360 - 180 + center
    lon[np.abs(dec) > 89.999999] = center
    poly = list(zip(lon, dec))
    parts = []
    for shift in (-360, 0, 360):
        piece = clip(clip([(x + shift, y) for x, y in poly], 1), -1)
        if len(piece) < 3:
            continue
        pts = []
        for (x, y), (u, v) in zip(piece[-1:] + piece[:-1], piece):
            if abs(abs(x) - 180) < 1e-6 and abs(x - u) < 1e-6:
                for val in np.linspace(y, v, max(2, int(abs(y - v) * 8) + 1))[1:-1]:
                    pts.append(project(x, val))
            pts.append(project(u, v))
        area = sum(a * d - b * c for (a, b), (c, d) in zip(pts, pts[1:] + pts[:1])) / 2
        if abs(area) > 0.001:
            parts.append(
                ("M" + " ".join(f"{x:g},{y:g}" for x, y in pts) + "Z", abs(area))
            )
    return "".join(p[0] for p in parts), sum(p[1] for p in parts)


def main():
    result = {}
    cover = np.zeros(hp.nside2npix(64), dtype=int)
    area = 0
    with (BASE / "manifests/regions.csv").open() as f:
        for row in csv.DictReader(f):
            r = row["region"]
            n = 2 ** (len(r) - 1)
            pix = int(r[0], 16) * n * n + int(r[1:], 4)
            step = (64 // n) ** 2
            cover[pix * step : (pix + 1) * step] += 1
            ra, dec = hp.pix2ang(n, pix, nest=True, lonlat=True)
            assert hp.ang2pix(n, ra, dec, nest=True, lonlat=True) == pix
            path, size = outline(n, pix, ra)
            expected = math.pi * 500 * 250 / (12 * n * n)
            assert abs(size / expected - 1) < 0.015, (r, size, expected)
            area += size
            result[r] = [
                pix,
                round(float(ra), 5),
                round(float(dec), 5),
                path,
                int(row["epoch_files"]) + int(row["gaia_source_files"]),
            ]
    assert len(result) == 1788 and np.all(cover == 1)
    assert abs(area / (math.pi * 500 * 250) - 1) < 1e-4
    (BASE / "web/sky.json").write_text(json.dumps(result, separators=(",", ":")) + "\n")
    print(
        len(result),
        "tiles, all 49152 children covered once, area ratio",
        area / (math.pi * 500 * 250),
    )


if __name__ == "__main__":
    main()
