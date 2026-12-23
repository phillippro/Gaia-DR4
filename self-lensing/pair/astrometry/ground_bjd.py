"""Re-time the 18 Motherway RVs with corresponding public NEID and APOGEE visit metadata."""

from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.optimize import least_squares

from compare_gaia import components

iers.conf.auto_download = False
root = Path(__file__).resolve().parent / "63082902"
g = pd.read_csv(root / "ground_rv.csv")
source = pd.read_csv(root / "gaia_source.csv").iloc[0]
target = SkyCoord(source.ra, source.dec, unit="deg")
n = pd.read_csv(root / "neid.csv").sort_values("obsjd")
a = pd.read_csv(root / "apogee.csv", comment="#").sort_values("jd")
assert len(a) == 3 and np.all(a.apogee_id == "2M07515777+1807352")
assert np.all(n.object == "TIC 63082902")
t = Time(
    a.jd.to_numpy(),
    format="jd",
    scale="utc",
    location=EarthLocation.from_geodetic(
        -105.8203 * u.deg, 32.7803 * u.deg, 2788 * u.m
    ),
)
bjd = (t.tdb + t.light_travel_time(target)).jd
a = a.assign(bjd_tdb=bjd, ref_jd=a.jd, archive_rv=a.vhelio, filename=a.file)
n = n.assign(
    bjd_tdb=n.ccfjdsum, ref_jd=n.obsjd, archive_rv=n.ccfrvmod, filename=n.l2filename
)
rows = []
for x in g.to_dict("records"):
    d = n if x["instrument"] == "NEID" else a
    matched = d[(d.ref_jd - x["jd"]).abs() < 0.01]
    assert len(matched) == 1
    item = matched.iloc[0]
    assert abs(item.archive_rv - x["radial_velocity"]) < 0.15
    rows.append(
        dict(
            **x,
            archive_jd=item.ref_jd,
            btjd_tdb=item.bjd_tdb - 2457000,
            archive_rv=item.archive_rv,
            filename=item.filename,
        )
    )
d = pd.DataFrame(rows)
d.to_csv(root / "ground_bjd.csv", index=False, float_format="%.10f")
print(
    d[
        [
            "instrument",
            "jd_minus_2457000",
            "archive_jd",
            "btjd_tdb",
            "radial_velocity",
            "archive_rv",
        ]
    ].to_string(index=False)
)


def err(x):
    _, _, dop = components(d.btjd_tdb.to_numpy(), x[0], x[1], np.deg2rad(x[2]), x[3])
    return (
        d.radial_velocity.to_numpy()
        - x[4] * dop
        - np.where(d.instrument == "NEID", x[5], x[6])
    )


fit = least_squares(
    err, [10.29862, 0.01643, 325.0, 2979.98, 73.03, 24.06, 24.06], x_scale="jac"
)
print("P,e,w,Tp,K,g_neid,g_apogee,rms", fit.x, np.sqrt(np.mean(fit.fun**2)))
print("residuals", fit.fun)
