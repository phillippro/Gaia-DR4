from fit import *
import re, requests
from concurrent.futures import ThreadPoolExecutor

earth = eph("earth_sun")


def sky(row, t):
    p = row[["x", "y", "z"]].values.astype(float)
    v = row[["vx", "vy", "vz"]].values.astype(float)
    dt = t - row.emit_tdb
    for _ in range(4):
        q = p + v * dt - 0.5 * K * p * dt**2 / np.linalg.norm(p) ** 3 - earth(t)
        dt = t - row.emit_tdb - np.linalg.norm(q) / 173.14463267424
    return np.degrees(np.arctan2(q[1], q[0])) % 360, np.degrees(
        np.arcsin(q[2] / np.linalg.norm(q))
    )


def query(item):
    i, r = item
    sid = int(r.source_id)
    p = D / "ztf" / f"{sid}.tbl"
    p.parent.mkdir(exist_ok=True)
    x, y = sky(r, r.t0_tdb)
    t = r.t0_tdb + jd0
    params = dict(
        POS=f"{x:.6f},{y:.6f}",
        SIZE="7",
        INTERSECT="OVERLAPS",
        WHERE=f"obsjd>{t - 4:.5f} AND obsjd<{t + 4:.5f}",
    )
    if not p.exists():
        try:
            resp = requests.get(
                "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci",
                params=params,
                timeout=110,
            )
            print(sid, resp.status_code, len(resp.content), resp.text[:90], flush=True)
            if resp.ok and "RowsRetrieved" in resp.text:
                p.write_text(resp.text)
        except Exception as e:
            print(e)
    n = (
        int(re.search(r"RowsRetrieved\s*=\s*(\d+)", p.read_text())[1])
        if p.exists()
        else -1
    )
    return [sid, x, y, t - 4, t + 4, n]


if __name__ == "__main__":
    a = pd.read_csv(R / "orbits--fine.csv")
    b = a.query("n_sm>=3 and chi2<3*dof and dchi_bound>9 and t0_tdb>2940")
    with ThreadPoolExecutor(4) as pool:
        t = pd.DataFrame(
            pool.map(query, b.iterrows()),
            columns=["source_id", "mid_ra", "mid_dec", "jd_start", "jd_end", "images"],
        )
        print(t)
        t.to_csv(R / "ztf.csv", index=False)
