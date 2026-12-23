from ztf import *
from astropy.table import Table
from astropy.io import fits
from matplotlib.path import Path as Poly
from ground import stations
import erfa


def project(s, t):
    A, B = sky(s, t)
    lon, x, z = stations()["I41"]
    jd = Time(t + jd0, format="jd", scale="tdb")
    m = erfa.c2t06a(jd.tt.jd1, jd.tt.jd2, jd.utc.jd1, jd.utc.jd2, 0.0, 0.0)
    obs = (
        m.T
        @ np.array([x * np.cos(np.radians(lon)), x * np.sin(np.radians(lon)), z])
        * 6378.137
        / 149597870.7
    )
    p = s[["x", "y", "z"]].values.astype(float)
    v = s[["vx", "vy", "vz"]].values.astype(float)
    dt = t - s.emit_tdb
    for _ in range(4):
        a = -K * p / np.linalg.norm(p) ** 3
        j = -K * (v - 3 * p * (p @ v) / (p @ p)) / np.linalg.norm(p) ** 3
        q = p + v * dt + 0.5 * a * dt**2 + j * dt**3 / 6 - earth(t) - obs
        dt = t - s.emit_tdb - np.linalg.norm(q) / 173.14463267424
    return np.degrees(np.arctan2(q[1], q[0])) % 360, np.degrees(
        np.arcsin(q[2] / np.linalg.norm(q))
    )


def check(row):
    sid, pid, utc, ra, de, lim, url = row
    p = Path("cache") / (str(pid) + ".fits")
    try:
        if not p.exists():
            r = requests.get(url, timeout=100)
            print(pid, r.status_code, len(r.content), flush=True)
            r.raise_for_status()
            p.write_bytes(r.content)
        with fits.open(p) as h:
            a = h[1].data
            if "ra" not in [x.lower() for x in a.names]:
                print(a.names)
                return row + ["column_check"]
            dd = 206264.806 * np.linalg.norm(
                vec(a["ra"].astype(float), a["dec"].astype(float)) - vec(ra, de), axis=1
            )
            i = dd.argmin()
            return row + [
                "ok",
                dd[i],
                a["ra"][i],
                a["dec"][i],
                (dd < 10).sum(),
                (dd < 60).sum(),
            ]
    except Exception as e:
        print(e, flush=True)
        return row + ["unavailable"]


if __name__ == "__main__":
    a = pd.read_csv(R / "orbits--fine.csv").set_index("source_id")
    tasks = []
    for p in sorted((D / "ztf").glob("*.tbl")):
        sid = int(p.stem)
        row = a.loc[sid]
        d = Table.read(p, format="ascii.ipac").to_pandas()
        for expid, g in d.groupby("expid"):
            v = g.iloc[0]
            t = (
                Time(v.obsjd + v.exptime / 172800, format="jd", scale="utc").tdb.jd
                - jd0
            )
            A, B = project(row, t)
            for x in g.itertuples():
                if not Poly(
                    [[getattr(x, "ra" + i), getattr(x, "dec" + i)] for i in "1234"]
                ).contains_point((A, B)):
                    continue
                dt = str(x.filefracday)
                url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{dt[:4]}/{dt[4:8]}/{dt[8:]}/ztf_{dt}_{x.field:06d}_{x.filtercode}_c{x.ccdid:02d}_o_q{x.qid}_psfcat.fits"
                tasks.append([sid, x.pid, x.obsdate, A, B, x.maglimit, url])
    print("frames", len(tasks), flush=True)
    pd.DataFrame(tasks).to_csv("cache/jobs.csv", index=False)
    with ThreadPoolExecutor(4) as pool:
        out = list(pool.map(check, tasks))
        f = pd.DataFrame(out)
        f.columns = "source_id pid utc ra dec maglimit url status sep ztf_ra ztf_dec n10 n60".split()[
            : f.shape[1]
        ]
        f.to_csv(R / "ztf_points.csv", index=False)
        print(f.drop(columns="url").to_string())
