from cdn import *
import numpy as np, pandas as pd, pyarrow.parquet as pq
from astropy.time import Time
from scipy.interpolate import CubicSpline
from io import StringIO

D = base / "data"
R = base / "results"
jd0 = 2455197.5


def table(name):
    t = (D / (name + ".txt")).read_text().split("$$SOE")[1].split("$$EOE")[0]
    return pd.read_csv(
        StringIO(t), header=None, skipinitialspace=True, na_values=["n.a."]
    )


def vec(a, b):
    a, b = np.radians(a), np.radians(b)
    return np.stack([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)], axis=-1)


def tracks(name):
    a = table(name)
    t = Time(a[0].values, format="jd", scale="utc").tcb.jd - jd0
    z = a[[3, 4, 5, 6, 7, 9, 11, 13, 16, 17]].values
    z[:, 0] = np.unwrap(z[:, 0], period=360)
    return t, CubicSpline(t, z)


def scan(name, gaps):
    t, H = tracks(name)
    out = []
    for f in urls("c")[4:]:
        p = get(f)
        pf = pq.ParquetFile(p)
        c = pf.metadata.row_group(0).column(0).statistics
        if c.max < t[0] or c.min > t[-1]:
            continue
        for a in pf.iter_batches(batch_size=180000):
            s = a.to_pandas()
            s = s[s.jd_time.between(t[0], t[-1])]
            if not len(s):
                continue
            tt = s.jd_time.values
            h = H(tt)
            uu = vec(h[:, 0], h[:, 1])
            for k in "12":
                ra, de, theta = [
                    s[v + "_fov" + k].values.astype(float)
                    for v in ["ra", "dec", "scan_angle"]
                ]
                dr = vec(ra, de) - uu
                d2 = (dr * dr).sum(1)
                idx = np.where(
                    (d2 < np.radians(0.57) ** 2)
                    & (d2 < np.roll(d2, 1))
                    & (d2 < np.roll(d2, -1))
                )[0]
                for i in idx:
                    if i in [0, len(s) - 1]:
                        continue
                    dt = (
                        5
                        * (d2[i - 1] - d2[i + 1])
                        / (d2[i - 1] + d2[i + 1] - 2 * d2[i])
                    )
                    x = tt[i] + dt / 86400
                    if abs(dt) > 5.1:
                        continue
                    aa, bb, th = np.radians([ra[i], de[i], theta[i]])
                    e = np.array([-np.sin(aa), np.cos(aa), 0])
                    n = np.cross(vec(ra[i], de[i]), e)
                    ac = -(dr[i] @ (np.cos(th) * e - np.sin(th) * n)) * 180 / np.pi
                    if abs(ac) > 0.53:
                        continue
                    obt = s.obmt_time.values[i] + dt * 1e9
                    agg = gaps.query(
                        'start_time <= @obt and end_time >= @obt and processing_module=="ASTRO"'
                    )
                    A, B, da, db, g, r, rho, elong, er1, er2 = H(x)
                    out.append(
                        [
                            name,
                            Time(x + jd0, format="jd", scale="tcb").utc.isot,
                            x,
                            obt / 2.16e13,
                            int(k) - 1,
                            A % 360,
                            B,
                            ac,
                            g,
                            theta[i],
                            (da * np.sin(th) + db * np.cos(th)) / 3.6,
                            (da * np.cos(th) - db * np.sin(th)) / 3.6,
                            r,
                            rho,
                            elong,
                            er1,
                            er2,
                            len(agg),
                        ]
                    )
    df = pd.DataFrame(
        out,
        columns="name utc tcb_offset rev fov ra dec ac_deg V_model scan_angle mu_al_mas_s mu_ac_mas_s r delta elong ra_3sig dec_3sig astro_gap_rows".split(),
    ).sort_values("rev")
    print(name, len(df))
    print(
        df[
            [
                "utc",
                "rev",
                "fov",
                "ac_deg",
                "V_model",
                "mu_al_mas_s",
                "mu_ac_mas_s",
                "astro_gap_rows",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    return df


def search_sso():
    curves = {n: tracks(n) for n in ["1I", "2I"]}
    best = []
    for b in pq.ParquetFile(get(urls("b")[0])).iter_batches(
        batch_size=200000,
        columns=["epoch", "ra", "dec", "transit_id", "approx_g_mag", "denomination"],
    ):
        z = b.to_pandas()
        for key, (t, H) in curves.items():
            s = z[z.epoch.between(t[0], t[-1])].copy()
            if not len(s):
                continue
            a = H(s.epoch.values)
            diff = vec(s.ra, s.dec) - vec(a[:, 0], a[:, 1])
            s["offset_arcsec"] = (
                np.degrees(2 * np.arcsin(np.linalg.norm(diff, axis=1) / 2)) * 3600
            )
            s["target"] = key
            best.append(s.nsmallest(3, "offset_arcsec"))
    m = pd.concat(best).sort_values("offset_arcsec").groupby("target").head(5)
    print(m.to_string(index=False))
    m.to_csv(R / "nearest_sso.csv", index=False)


if __name__ == "__main__":
    g = pd.read_parquet(get(urls("g")[0]))
    q = pd.concat([scan(n, g) for n in ("1I", "2I")])
    q.to_csv(R / "windows.csv", index=False)
    search_sso()
