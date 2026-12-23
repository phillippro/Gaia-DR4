"""Repeat the independent three- and nine-pixel checks for the second target."""

from concurrent.futures import ThreadPoolExecutor

import pandas as pd

import alternate_apertures as ap

ap.SID = "668547707285277440"
ap.RA, ap.DEC = 117.9904814, 18.1263764
ap.SECTORS = (44, 45, 46, 71, 72, 1751)
if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(ap.aperture, ap.SECTORS))
    for size in (3, 5, 9):
        d = pd.concat([r[size] for r in rows]).sort_values("t")
        d.to_csv(
            f"second_ap{size}.csv.gz",
            float_format="%.11g",
            index=False,
            compression={"method": "gzip", "compresslevel": 1},
        )
