"""Revisit the only alarm without a fixed-source match at 0.5 arcsec.
Use independent FoV crossings away from the original pair of transits."""

from onboard import *


def windows():
    out = []
    for f in urls("c")[4:]:
        for a in pq.ParquetFile(get(f)).iter_batches(batch_size=180000):
            s = a.to_pandas()
            for k in "12":
                mask = (s["ra_fov" + k] - 294).abs() < 0.6
                for i in np.flatnonzero(
                    (mask & ((s["dec_fov" + k] + 24.68).abs() < 0.6)).values
                ):
                    x = s.iloc[i]
                    d = np.hypot(
                        (x["ra_fov" + k] - 294.008) * 0.909, x["dec_fov" + k] + 24.6817
                    )
                    if d < 0.285 and abs(x.jd_time - 3619.2) > 2:
                        out.append([x.jd_time, x.obmt_time / 2.16e13, int(k) - 1, d])
    a = pd.DataFrame(out, columns="t rev fov dist".split()).sort_values("dist")
    return (
        a.drop_duplicates(subset="rev")
        .assign(key=lambda r: r["rev"].round(2))
        .drop_duplicates("key")
        .head(12)
    )


def process(task):
    t, ss, rows = task
    p = get(t)
    out = []
    for b in pq.ParquetFile(p).iter_batches(batch_size=300000, row_groups=rows):
        tid = b.column("transit_id").to_numpy()
        rev = (tid >> 17) * (0.0002048 / 21600)
        for j, row in ss.iterrows():
            use = (
                (np.abs((rev - row.rev) * 21600) < 90)
                & (((tid >> 15) & 3) == row.fov)
                & (b.column("virtual_object_flag").to_numpy() == 0)
            )
            if not use.any():
                continue
            a = b.filter(use).to_pandas()
            for i, v in enumerate(U):
                dd = (
                    np.linalg.norm(
                        vec(
                            a.ra_low_precision.to_numpy().astype(float),
                            a.dec_low_precision.to_numpy().astype(float),
                        )
                        - v,
                        axis=1,
                    )
                    * 206264.806
                )
                s = a[dd < 12].copy()
                s["which"] = i
                s["sep"] = dd[dd < 12]
                s["tcb"] = row.t
                s["approx_g"] = 21 - s.g_mag / 64
                out.append(s)
    p.unlink()
    return out


if __name__ == "__main__":
    import onboard

    w = windows().reset_index(drop=True)
    print(w, flush=True)
    onboard.w = w
    w.to_csv(R / "revisit_windows.csv", index=False)
    pair = (
        pd.read_csv(D / "linked.csv")
        .query("source_id==-4167726639")
        .sort_values("epoch")
    )
    U = vec(pair.ra.values, pair.dec.values)
    L = [
        t
        for t in urls("a")
        if int(re.search("rev([0-9]+)", t[0])[1]) in (w.rev // 4 * 4).values
    ]
    with cf.ThreadPoolExecutor(8) as pool:
        tasks = [t for t in pool.map(examine, L) if t]
    print(len(tasks), flush=True)
    with cf.ThreadPoolExecutor(4) as pool:
        data = [r for res in pool.map(process, tasks) for r in res]
    a = pd.concat(data).drop_duplicates(["which", "transit_id"]).sort_values("sep")
    a.to_csv(R / "revisit.csv", index=False)
    print(
        a[["transit_id", "which", "sep", "tcb", "approx_g"]]
        .head(18)
        .to_string(index=False)
    )
