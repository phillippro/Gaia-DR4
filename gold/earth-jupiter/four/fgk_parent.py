"""Construct photometric Hipparcos FGK parent counts. Python 3.9+, stdlib.
Run in this directory. See FGK.md for citations, definitions and limitations.
"""
from collections import Counter
import csv
import gzip
import hashlib
import math
from pathlib import Path
from statistics import median
import struct
from urllib.request import urlopen


def cache(path, url, checksum):
    path = Path(path)
    data = path.read_bytes() if path.exists() else urlopen(url, timeout=300).read()
    if hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError(f"Unrecognized version or partial download of {path}")
    if not path.exists():
        path.write_bytes(data)
    return path


def parent():
    hgca = cache(
        "HGCA_vEDR3.fits",
        "https://raw.githubusercontent.com/t-brandt/orvara/"
        "764dae85c90c030431ebf5c722ce32e3729b28ba/HGCA_vEDR3.fits",
        "23684d583baaa236775108b360c650e79770a695e16914b1201f290c1826065c",
    )
    hyg = cache(
        "hygdata_v40.csv.gz",
        "https://raw.githubusercontent.com/astronexus/HYG-Database/main/"
        "hyg/CURRENT/hygdata_v40.csv.gz",
        "8e3ff9e67445e558a759b117910850cff1b1d4d492f45f715c2ee2db3d869bac",
    )
    # Wright (2005) erratum, ascending powers of Johnson B-V.
    coefs = (1.11255, 5.79062, -16.76829, 76.47777, -140.08488, 127.38044,
             -49.71805, -8.24265, 14.07945, -3.43155)
    mag = {}
    with gzip.open(hyg, "rt", encoding="utf8") as f:
        for r in csv.DictReader(f):
            if r["hip"] and r["mag"] and r["ci"]:
                hip = int(r["hip"])
                assert hip not in mag
                mag[hip] = float(r["mag"]), float(r["ci"])
    assert len(mag) == 116811
    data = hgca.read_bytes()
    # Pinned FITS binary table, 3 header blocks following the primary.
    # First two columns are HIP and Gaia EDR3 IDs. Columns 8 and 9
    # (bytes 44 and 48) are Gaia parallax and its standard error in mas.
    hip_seen, sid_seen = set(), set()
    tally = Counter()
    stars = []
    for i in range(115346):
        hip, sid, plx, err = struct.unpack_from(">iq32xff", data, 11520 + i * 172)
        assert hip not in hip_seen and sid not in sid_seen
        hip_seen.add(hip)
        sid_seen.add(sid)
        if not (plx >= 10 and 0 < err <= plx / 10):
            continue
        tally["within_100pc_snr10"] += 1
        if hip not in mag:
            continue
        v, bv = mag[hip]
        tally["with_photometry"] += 1
        if not 0.30 <= bv < 1.40:
            continue
        tally["in_color_range"] += 1
        mv = v + 5 * math.log10(plx) - 10
        offset = mv - sum(c * bv ** j for j, c in enumerate(coefs))
        if abs(offset) <= 1.0:
            stars.append((1000 / plx, bv, v, abs(offset)))
    print(dict(tally))
    return stars


def summarize(stars, output="fgk_bins.csv"):
    edges = (0.30, 0.40, 0.58, 0.82, 1.40)
    with open(output, "w", encoding="utf8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("lo_pc hi_pc lo_bv hi_bv n n_tight median_V median_pc".split())
        for lo in range(0, 100, 5):
            for a, b in zip(edges, edges[1:]):
                z = [r for r in stars if lo < r[0] <= lo+5 and a <= r[1] < b]
                w.writerow([lo, lo+5, a, b, len(z), sum(r[3] <= 0.6 for r in z),
                            round(median(r[2] for r in z), 4) if z else "",
                            round(median(r[0] for r in z), 4) if z else ""])
    for cut in (0.30, 0.40):
        for dmax in (15, 30, 50, 75, 100):
            z = [r for r in stars if r[0] <= dmax and r[1] >= cut]
            print("B-V >=", cut, "up to", dmax, "pc", len(z),
                  "tight", sum(r[3] <= 0.6 for r in z))


if __name__ == "__main__":
    summarize(parent())
