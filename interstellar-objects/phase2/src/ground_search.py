"""Refit ground tracklets against each Gaia transit separately and against the original group."""

from common import *
import ground, fit, erfa, tempfile
from fit import rows, eph, tdb


def pack():
    frames = []
    st = ground.stations()
    for name in ["itf", "UnnObs", "CmtObs"]:
        fn = O / (name + "_local.csv.gz")
        if not fn.exists():
            continue
        a = pd.read_csv(
            fn, dtype={"station": str, "tag": str, "ref": str}, keep_default_na=False
        )
        a["catalog"] = name
        a["tag"] = a.tag.str.strip()
        frames.append(a)
    f = pd.concat(frames, ignore_index=True)
    f = (
        f[f.station.isin(st) & (f.tag != "")]
        .merge(sel[["tid", "source_id", "visit"]], on="tid")
        .copy()
    )
    utc = Time(f.t.values + jd0, format="jd", scale="utc")
    t = utc.tdb.jd - jd0
    f["tdb"] = t
    lon, x, z = np.array([st[s] for s in f.station]).T
    e = (
        np.stack([x * np.cos(np.radians(lon)), x * np.sin(np.radians(lon)), z], 1)
        * 6378.137
        / 149597870.7
    )
    m = erfa.c2t06a(utc.tt.jd1, utc.tt.jd2, utc.jd1, utc.jd2, 0.0, 0.0)
    f[["ox", "oy", "oz"]] = eph("earth_sun")(t) + np.einsum("nji,nj->ni", m, e)
    f[["ux", "uy", "uz"]] = vec(f.ra.values, f.dec.values)
    f["night"] = np.floor(f.t + 0.5).astype(int)
    return f


def context(sid, tid, times, unit, only_sm=False):
    mid, F, obs, ref = fit.make(sid)
    if tid is None:
        return mid, F, obs, ref
    m = fit.bundles[sid]
    c = fit.ccd[sid]
    mask = np.r_[m.transit_id.values == tid, c.transit_id.values == tid]
    if only_sm:
        mask[len(m) :] = False
    obs = obs[mask].copy()
    first = m[m.transit_id == tid].iloc[0]
    ref0 = vec(first.ra, first.dec)
    t0 = first.t
    drift = times.mean() - t0
    if abs(drift) > 0.08:
        rate = ((unit.mean(0) - ref0) @ F / drift)[:2]
    else:
        rate = ((unit[-1] - unit[0]) @ F / (times[-1] - times[0]))[:2]
    obs[:, 0] += mid - t0
    return (
        t0,
        F,
        np.ascontiguousarray(obs),
        np.r_[fit.gaia(t0) @ F, fit.gaia(t0, 1) @ F, rate],
    )


def test(sid, tid, g, sm=False, offset=0.0):
    times = g.tdb.values
    u = g[["ux", "uy", "uz"]].to_numpy()
    mid, F, obs, ref = context(sid, tid, times, u, sm)
    val = g[["ox", "oy", "oz"]].to_numpy()
    gr = rows(times - mid, val, u, F, np.tile(np.eye(2) * 800**2, (len(g), 1, 1)))
    gr[:, 4] += offset * 1000
    best = ground.opt(np.vstack((obs, gr)), ref)
    nu = 2 * (len(obs) + len(g)) - 6
    return [nu, best[0], best[0] / max(1, nu), np.exp(best[10]), best[11], best[3]]


def main():
    g = pack()
    out = []
    seen = set()
    for (sid, tid, visit, cat, tag, station, night), v in g.groupby(
        ["source_id", "tid", "visit", "catalog", "tag", "station", "night"]
    ):
        v = v.sort_values("tdb").drop_duplicates("tdb")
        if len(v) < 2 or np.ptp(v.t) * 1440 < 3:
            continue
        base = (sid, cat, tag, station, night)
        for which, anchor in [("single", tid), ("chain", None)]:
            key = (*base, tuple(v.t))
            if anchor is None:
                if key in seen:
                    continue
                seen.add(key)
            out.append(
                [
                    sid,
                    str(tid) if anchor else "",
                    visit if anchor else 0,
                    cat,
                    tag,
                    station,
                    night,
                    len(v),
                    np.ptp(v.t) * 1440,
                    which,
                    *test(sid, anchor, v),
                ]
            )
    a = pd.DataFrame(
        out,
        columns="source_id tid visit catalog tag station night N minutes mode dof chi2 reduced rho vr E2".split(),
    ).sort_values("reduced")
    a.to_csv(R / "ground_fits.csv", index=False)
    print(a.groupby(["mode", "catalog"]).reduced.agg(["size", "min"]))
    print(a.head(6).to_string(index=False))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as d:
        os.chdir(d)
        fit.init()
        main()
