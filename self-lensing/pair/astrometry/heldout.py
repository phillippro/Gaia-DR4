"""Additional archival RV values for checking the timing of TIC 63082902.

LAMOST DR11 V/162 RVs with DATE-OBS (UTC) from each LAMOST public FITS file.
The comparison assumes the NEID zero-point for LAMOST only as a rough test.
"""

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation
from astropy.time import Time

from compare_gaia import components
from ground_bjd import d, fit, n, root, target

other = n[
    (~n.filename.isin(d.filename))
    & (n.rejected == 0)
    & (n.flagged == 0)
    & (n.dvrms > 0)
    & (n.dvrms < 1)
]
loc = EarthLocation.from_geodetic(117.574 * u.deg, 40.395 * u.deg, 960 * u.m)
lmj = [
    (92610126, "2012-12-21T16:52:33.58", 93.76, 5.71),
    (881908028, "2021-01-16T15:02:49.29", 34.05, 3.72),
]
t = Time([v[1] for v in lmj], scale="utc", format="isot", location=loc)
tj = (t.tdb + t.light_travel_time(target)).jd - 2457000
rows = [
    ("NEID", x.filename, x.bjd_tdb - 2457000, x.ccfrvmod, x.dvrms)
    for x in other.itertuples()
]
rows.extend(("LAMOST", str(x[0]), y, x[2], x[3]) for x, y in zip(lmj, tj))
chk = pd.DataFrame(
    rows,
    columns=[
        "instrument",
        "filename_or_obsid",
        "btjd_tdb",
        "radial_velocity",
        "radial_velocity_error",
    ],
)
x = fit.x
_, _, dop = components(chk.btjd_tdb.to_numpy(), x[0], x[1], np.deg2rad(x[2]), x[3])
chk["pred_neid_zp"] = x[4] * dop + x[5]
chk["residual"] = chk.radial_velocity - chk.pred_neid_zp
print(chk.to_string(index=False))
chk.to_csv(root / "heldout.csv", index=False, float_format="%.9f")
