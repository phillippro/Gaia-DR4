"""Look for field recurrences of each of 17 input positions at distinct Gaia visits."""

from common import *
from cdn import urls, get
import onboard, re, concurrent.futures as cf
import pyarrow.parquet as pq


def windows():
    w = sel.copy()
    w["rev"] = (w.transit_id.values >> 17) * 0.0002048 / 21600
    w["kind"] = "chain"
    out = []
    for f in urls("c")[4:]:
        for batch in pq.ParquetFile(get(f)).iter_batches(batch_size=240000):
            s = batch.to_pandas()
            for k in "12":
                a = s["ra_fov" + k].values
                d = s["dec_fov" + k].values
                for sid, h in sel.groupby("source_id"):
                    ra = h.ra.mean()
                    dec = h.dec.mean()
                    ix = np.flatnonzero(
                        (np.abs(a - ra) < 0.55) & (np.abs(d - dec) < 0.3)
                    )
                    for i in ix:
                        dist = np.hypot(
                            (a[i] - ra) * np.cos(np.radians(dec)), d[i] - dec
                        )
                        if (
                            dist < 0.23
                            and abs(s.jd_time.values[i] - h.epoch.mean()) > 3
                        ):
                            out.append(
                                (
                                    sid,
                                    s.jd_time.values[i],
                                    s.obmt_time.values[i] / 2.16e13,
                                    int(k) - 1,
                                    dist,
                                )
                            )
    y = pd.DataFrame(
        out, columns=["source_id", "epoch", "rev", "fov", "dist"]
    ).sort_values("dist")
    y["rkey"] = np.rint(y.rev * 10).astype(int)
    y = y.drop_duplicates(["source_id", "rkey"]).groupby("source_id").head(6)
    y["kind"] = "extra"
    return pd.concat(
        [
            w[["source_id", "epoch", "rev", "fov", "kind"]],
            y[["source_id", "epoch", "rev", "fov", "kind"]],
        ],
        ignore_index=True,
    )


def process(task):
    t, ss, rows = task
    path = C / "p2" / Path(t[0]).name.replace(".parquet", ".csv")
    if path.is_file():
        return pd.read_csv(path)
    p = get(t)
    out = []
    for b in pq.ParquetFile(p).iter_batches(batch_size=350000, row_groups=rows):
        tid = b.column("transit_id").to_numpy()
        rev = (tid >> 17) * (0.0002048 / 21600)
        for j, x in ss.iterrows():
            use = (
                (np.abs((rev - x.rev) * 21600) < 95)
                & (((tid >> 15) & 3) == x.fov)
                & (b.column("virtual_object_flag").to_numpy() == 0)
            )
            if not use.any():
                continue
            a = b.filter(use).to_pandas()
            for u in sel[sel.source_id == x.source_id].itertuples():
                dd = near(
                    a.ra_low_precision.to_numpy().astype(float),
                    a.dec_low_precision.to_numpy().astype(float),
                    u.ra,
                    u.dec,
                )
                keep = dd < (300 if x.kind == "chain" else 15)
                q = a[keep].copy()
                q["ref_tid"] = u.tid
                q["sid"] = u.source_id
                q["sep"] = dd[keep]
                q["win"] = j
                q["approx_g"] = 21 - q.g_mag / 64
                out.append(q)
    if out:
        df = pd.concat(out)
        df.to_csv(path, index=False)
    else:
        df = pd.DataFrame()
    p.unlink(missing_ok=True)
    return df


if __name__ == "__main__":
    # Use a dedicated temporary download area; reuse scan law files in C.
    tmp = C / "p2"
    tmp.mkdir(exist_ok=True)
    os.chdir(C.parent)
    if C.name != "cache":
        raise ValueError("P2_CACHE should end in /cache")
    w = windows()
    w.to_csv(O / "gaia_windows.csv", index=False)
    onboard.w = w
    print("windows", len(w), flush=True)
    L = [
        t
        for t in urls("a")
        if int(re.search("rev([0-9]+)", t[0])[1]) in (w.rev // 4 * 4).values
    ]
    with cf.ThreadPoolExecutor(7) as pool:
        tasks = [v for v in pool.map(onboard.examine, L) if v]
    pd.DataFrame([t for t, _, _ in tasks], columns=["url", "size"]).to_csv(
        O / "gaia_files.csv", index=False
    )
    print("tasks", len(tasks), flush=True)
    os.chdir(tmp)
    Path("cache").mkdir(exist_ok=True)
    with cf.ThreadPoolExecutor(4) as pool:
        a = (
            pd.concat(list(pool.map(process, tasks)))
            .drop_duplicates(["ref_tid", "transit_id"])
            .sort_values("sep")
        )
    a.to_csv(O / "gaia_field.csv.gz", index=False)
    print(a[a.sep < 0.6].groupby("ref_tid").size())
