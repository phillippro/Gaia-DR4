from scan import *
import re, time
import io


def meta(t):
    u, n = t
    f = Path("cache") / (u.split("/")[-1] + ".meta")
    if not f.exists():
        for j in range(3):
            try:
                with requests.get(
                    u,
                    headers={"Range": "bytes=" + str(n - 49152) + "-"},
                    timeout=85,
                    stream=True,
                ) as r:
                    assert r.status_code == 206
                    f.write_bytes(r.content)
                break
            except Exception as ex:
                print("footer", ex, flush=True)
                time.sleep(1)
    return pq.read_metadata(io.BytesIO(f.read_bytes()))


def examine(t):
    k = int(re.search("rev([0-9]+)", t[0])[1])
    ss = w[(w.rev - k).between(-0.006, 4.006)]
    if not len(ss):
        return
    m = meta(t)
    rows = []
    for i in range(m.num_row_groups):
        c = m.row_group(i).column(1).statistics
        a, b = [(v >> 17) * 0.0002048 / 21600 for v in (c.min, c.max)]
        if ss.rev.between(a - 0.006, b + 0.006).any():
            rows.append(i)
    if rows:
        return t, ss, rows


def run(task):
    t, ss, rows = task
    path = R / (Path(t[0]).stem + ".csv.gz")
    if path.exists():
        return
    p = get(t)
    data = []
    for b in pq.ParquetFile(p).iter_batches(batch_size=300000, row_groups=rows):
        tid = b.column("transit_id").to_numpy()
        rev = (tid >> 17) * (0.0002048 / 21600)
        for j, row in ss.iterrows():
            dt = (rev - row.rev) * 21600
            use = (
                (np.abs(dt) < 116)
                & (((tid >> 15) & 3) == row.fov)
                & (b.column("virtual_object_flag").to_numpy() == 0)
            )
            if not use.any():
                continue
            s = b.filter(use).to_pandas()
            tm = dt[use]
            s["dt_s"] = tm
            s["wid"] = j
            v = H[row["name"]](row.tcb_offset + tm / 86400)
            vd = vec(
                s.ra_low_precision.values.astype(float),
                s.dec_low_precision.values.astype(float),
            ) - vec(v[:, 0], v[:, 1])
            s["sep"] = np.degrees(2 * np.arcsin(np.linalg.norm(vd, axis=1) / 2)) * 3600
            s["approx_g"] = 21 - s.g_mag / 64
            s["ac_arcsec"] = (
                vd
                @ np.array([-np.sin(np.radians(row.ra)), np.cos(np.radians(row.ra)), 0])
                * np.cos(np.radians(row.scan_angle))
                - vd
                @ np.cross(
                    vec(row.ra, row.dec),
                    np.array(
                        [-np.sin(np.radians(row.ra)), np.cos(np.radians(row.ra)), 0]
                    ),
                )
                * np.sin(np.radians(row.scan_angle))
            ) * 206264.806
            data.append(s)
    if data:
        a = pd.concat(data)
        stats = a.groupby("wid").agg(
            {
                "sep": ["size", "min"],
                "dt_s": ["min", "max"],
                "ac_arcsec": ["min", "max"],
            }
        )
        print(p.name, stats.to_string(), flush=True)
        a.to_csv(path, index=False)
    else:
        print("no records", p.name)
    p.unlink()


if __name__ == "__main__":
    w = pd.read_csv(R / "windows.csv")
    H = {n: tracks(n)[1] for n in ("1I", "2I")}
    L = urls("a")
    L.sort(key=lambda t: "rev08" not in t[0] and "rev05756" not in t[0])
    with cf.ThreadPoolExecutor(8) as e, cf.ThreadPoolExecutor(4) as pool:
        tasks = []
        jobs = []
        for future in cf.as_completed(
            [
                e.submit(examine, t)
                for t in L
                if int(re.search("rev([0-9]+)", t[0])[1]) in (w.rev // 4 * 4).values
            ]
        ):
            v = future.result()
            if v:
                tasks.append(v[0][0])
                jobs.append(pool.submit(run, v))
        (base / "queries" / "af_files.txt").write_text("\n".join(tasks) + "\n")
        for j in jobs:
            j.result()
