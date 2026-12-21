import numpy as np, pandas as pd
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, SkyCoord
import astropy.units as u

d = pd.read_csv("orbits.csv", dtype={"source_id": str}).set_index(
    "gaia_black_hole_name"
)
for num in [1, 22, 4]:
    r = d.loc["Gaia-BH" + str(num)]
    t = Table.read("data/" + r.source_id + ".xml", format="votable")
    A = []
    for row in t:
        a, e, flag, th, m = [
            np.ma.array(row[k]).filled(0)
            for k in [
                "centroid_pos_al",
                "centroid_pos_error_al",
                "used_by_agis_al",
                "scan_pos_angle",
                "obs_time_tcb",
            ]
        ]
        ok = flag.astype(bool) & (e > 0) & np.isfinite(a + e)
        if ok.sum() < 2:
            continue
        w = e[ok] ** -2

        def avg(x):
            return np.average(x[ok], weights=w)

        A.append(
            [
                (avg(m) + row["obs_time_bary_corr"]) / 86400e9,
                np.deg2rad(avg(th)),
                row["parallax_factor_al"],
                avg(a),
                w.sum() ** -0.5,
                ok.sum(),
            ]
        )
    A = np.array(A)
    A[:, 0] = Time(A[:, 0] + 2455197.5, format="jd", scale="tcb").tdb.jd - 2458000
    np.savetxt(f"a{num}", A)
    v = Table.read("data/r" + r.source_id + ".xml", format="votable")
    ok = v["rv_validity_flag"] & np.isfinite(v["radial_velocity"].filled(np.nan))
    v = v[ok]
    R = np.array(
        [
            Time(v["obs_time_rv"] + 2455197.5, format="jd", scale="tcb").tdb.jd
            - 2458000,
            v["radial_velocity"],
            v["radial_velocity_error"],
            np.zeros(len(v)),
        ]
    ).T
    if num != 4:
        if num == 1:
            X = np.loadtxt("bh1.dat", dtype=str)
            j = np.unique(X[:, 3], return_inverse=True)[1]
            tm, y, err = X[:, :3].astype(float).T
        else:
            tm = 2400000.5 + np.array(
                [61070.275226, 61075.247461, 61078.304316, 61134.093745]
            )
            y = [76.90, 64.45, 58.62, -64.81]
            err = [0.55, 0.33, 0.53, 0.42]
            j = np.zeros(4)
        T = Time(tm, format="jd", scale="utc").tdb
        bc = (
            SkyCoord(r.ra * u.deg, r.dec * u.deg).cartesian.xyz.value
            @ get_body_barycentric("sun", T).xyz.to_value(u.au)
            * 499.00478
            / 86400
        )
        R = np.vstack([np.array([T.jd - 2458000 + bc, y, err, 1 + j]).T, R])
    np.savetxt(f"v{num}", R)
    print(num, A.shape, R.shape, np.median(A[:, 4]), R[:2])
