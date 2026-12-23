from fit import *
import fit as fit
import erfa


def stations():
    obs = {}
    for s in (D / "obscodes.txt").read_text().splitlines():
        try:
            obs[s[:3]] = [float(s[i:j]) for i, j in ((4, 13), (13, 21), (21, 30))]
        except:
            continue
    return obs


def load():
    frames = []
    st = stations()
    for cat in ["itf", "UnnObs", "CmtObs"]:
        f = pd.read_csv(
            "cache/" + cat + ".csv",
            dtype={"station": str, "tag": str, "ref": str},
            keep_default_na=False,
        )
        f["cat"] = cat
        f["tag"] = f.tag.str.strip()
        f = f[f.station.isin(st) & (f.tag != "")].copy()
        print(cat, len(f), f.source_id.nunique(), f.station.nunique(), flush=True)
        frames.append(f)
    f = pd.concat(frames, ignore_index=True)
    utc = Time(f.t.values + jd0, format="jd", scale="utc")
    t = utc.tdb.jd - jd0
    f["tdb"] = t
    lon, x, z = np.array([st[s] for s in f.station]).T
    # Approximate UT1 by UTC, zero polar motion. Transform ITRS into GCRS.
    e = (
        np.stack([x * np.cos(np.radians(lon)), x * np.sin(np.radians(lon)), z], 1)
        * 6378.137
        / 149597870.7
    )
    m = erfa.c2t06a(utc.tt.jd1, utc.tt.jd2, utc.jd1, utc.jd2, 0.0, 0.0)
    p = eph("earth_sun")(t) + np.einsum("nji,nj->ni", m, e)
    f[["ox", "oy", "oz"]] = p
    f[["ux", "uy", "uz"]] = vec(f.ra.values, f.dec.values)
    f["night"] = np.floor(f.t + 0.5).astype(int)
    return f


def opt(obs, ref):
    x, y = np.meshgrid(
        np.linspace(np.log(0.05), np.log(8), 80), np.linspace(-100, 100, 17)
    )
    g = np.stack([x.ravel(), y.ravel()], 1)
    step = np.array([np.log(160) / 79, 12.5])
    offs = np.array(np.meshgrid(range(-1, 2), range(-1, 2))).reshape(2, -1).T
    best = None
    for i in range(17):
        z = calc(obs, ref, g)
        j = np.argmin(z[:, 0])
        if best is None or z[j, 0] < best[0]:
            best = np.r_[z[j], g[j]]
        if i == 0 and best[0] > 2e8:
            break
        if i == 5 and best[0] > 5e5:
            break
        if i == 10 and best[0] > 5e3:
            break
        step *= 0.5
        choose = np.argpartition(z[:, 0], min(5, len(z) - 1))[:5]
        g = np.unique((g[choose, None, :] + offs * step).reshape(-1, 2), axis=0)
        g = g[
            (np.abs(g[:, 1]) <= 100)
            & (g[:, 0] >= np.log(0.05))
            & (g[:, 0] <= np.log(8))
        ]
    return best


def work(item):
    id, ii = item
    mid, F, obs, ref = make(id)
    a = []
    for cat, tag, station, night, val in ii:
        gr = rows(
            val[:, 0] - mid,
            val[:, 1:4],
            val[:, 4:7],
            F,
            np.tile(np.eye(2) * 800**2, (len(val), 1, 1)),
        )
        z = opt(np.vstack([obs, gr]), ref)
        a.append(
            [
                id,
                cat,
                tag,
                station,
                night,
                len(val),
                np.ptp(val[:, 0]) * 1440,
                z[0],
                2 * (len(obs) + len(gr)) - 6,
                z[3],
                np.exp(z[10]),
                z[11],
            ]
        )
    return a


if __name__ == "__main__":
    init()
    g = load()
    g.to_parquet("cache/local.parquet", index=False)
    jobs = {}
    for (sid, c, t, s, k), f in g.groupby(
        ["source_id", "cat", "tag", "station", "night"]
    ):
        if len(f) < 2 or np.ptp(f.t.values) * 1440 < 3:
            continue
        jobs.setdefault(sid, []).append(
            (c, t, s, k, f[["tdb", "ox", "oy", "oz", "ux", "uy", "uz"]].to_numpy())
        )
    print(len(jobs), sum(map(len, jobs.values())), flush=True)
    with mp.get_context("fork").Pool(5) as pool:
        out = [
            z for rr in pool.imap_unordered(work, jobs.items(), chunksize=3) for z in rr
        ]
    a = pd.DataFrame(
        out,
        columns="source_id cat tag station night N span_min chi2 dof E2 rho vr".split(),
    )
    a["reduced"] = a.chi2 / a.dof
    a = a.sort_values("reduced")
    a.to_csv(R / "ground_test.csv", index=False)
    print(
        a.groupby("cat").reduced.agg(["size", "min"]), a.head(20).to_string(index=False)
    )
    b = a[a.reduced < 10].merge(g, on=["source_id", "cat", "tag", "station", "night"])
    b.to_csv(R / "ground_followup.csv", index=False)
