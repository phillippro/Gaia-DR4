from onboard import meta
from scan import *
import re


def select(t):
    k = int(re.search("rev([0-9]+)", t[0])[1])
    ss = sample[(sample.rev - k).between(-0.006, 4.006)]
    if not len(ss):
        return
    m = meta(t)
    rows = []
    for i in range(m.num_row_groups):
        c = m.row_group(i).column(1).statistics
        if ss.transit_id.between(c.min, c.max).any():
            rows.append(i)
    if rows:
        return t, ss, rows


def run(task):
    t, ss, rows = task
    path = Path("cache/af") / (t[0].split("/")[-1] + ".csv.gz")
    if path.exists():
        m = meta(t)
        ids = {
            i
            for i in ss.transit_id
            if any(
                m.row_group(j).column(1).statistics.min
                <= i
                <= m.row_group(j).column(1).statistics.max
                for j in rows
            )
        }
        if ids.issubset(set(pd.read_csv(path).transit_id)):
            return
    p = get(t)
    data = []
    for b in pq.ParquetFile(p).iter_batches(batch_size=500000, row_groups=rows):
        tid = b.column("transit_id").to_numpy()
        for id, g in ss.groupby("source_id"):
            use = np.zeros(len(tid), bool)
            for tr in g.transit_id.values:
                if tr < tid.min() - int(4e10) or tr > tid.max() + int(4e10):
                    continue
                use |= (np.abs(tid - tr) < int(4e10)) & (
                    ((tid >> 15) & 3) == ((tr >> 15) & 3)
                )
            if not use.any():
                continue
            z = b.filter(
                use & (b.column("virtual_object_flag").to_numpy() == 0)
            ).to_pandas()
            h = sample[sample.source_id == id]
            dd = (
                np.linalg.norm(
                    vec(
                        z.ra_low_precision.to_numpy().astype(float),
                        z.dec_low_precision.to_numpy().astype(float),
                    )[:, None]
                    - vec(h.ra.values, h.dec.values)[None],
                    axis=2,
                )
                * 206264.8
            )
            z = z[dd.min(axis=1) < 75].copy()
            z["source_id"] = id
            data.append(z)
    if data:
        pd.concat(data).to_csv(path, index=False)
    p.unlink()


def summary():
    z = pd.concat(
        [pd.read_csv(p) for p in Path("cache/af").glob("*.csv.gz")]
    ).drop_duplicates(["source_id", "transit_id"])
    z.to_csv(R / "star_windows.csv", index=False)
    out = []
    for s in sample.itertuples():
        a = z[z.source_id == s.source_id]
        o = a[a.transit_id == s.transit_id]
        if len(o) == 0:
            print("missing id", s.source_id, s.transit_id)
            continue
        r = o.iloc[0]
        b = a[np.abs(a.transit_id - s.transit_id) > 4e10]
        dd = (
            np.linalg.norm(
                vec(b.ra_low_precision.values, b.dec_low_precision.values)
                - vec(r.ra_low_precision, r.dec_low_precision),
                axis=1,
            )
            * 206264.8
        )
        out.append(
            [
                s.source_id,
                s.transit_id,
                s.ra,
                s.dec,
                21 - r.g_mag / 64,
                len(b),
                dd.min(initial=1e7),
                len(set((b.transit_id.values[dd < 0.5] // 10**11).tolist())),
            ]
        )
    out = pd.DataFrame(
        out,
        columns="source_id transit_id ra dec G others nearest_repeat_arcsec n_repeat".split(),
    )
    out.to_csv(R / "star_check.csv", index=False)
    print(
        out.groupby("source_id")
        .agg({"ra": "size", "nearest_repeat_arcsec": "min", "n_repeat": "sum"})
        .to_string()
    )


if __name__ == "__main__":
    Path("cache/af").mkdir(parents=True, exist_ok=True)
    a = pd.read_csv(R / "orbits--fine.csv")
    ids = a[(a.n_sm >= 2) & (a.chi2 < 3 * a.dof) & (a.dchi_bound > 9)].source_id
    sample = pd.read_csv(D / "linked.csv")
    sample = sample[sample.source_id.isin(ids)].copy()
    sample["rev"] = (sample.transit_id.values >> 17) * 0.0002048 / 21600
    L = [
        t
        for t in urls("a")
        if int(re.search("rev([0-9]+)", t[0])[1]) in (sample.rev // 4 * 4).values
    ]
    print(len(L), len(ids), flush=True)
    with cf.ThreadPoolExecutor(9) as e, cf.ThreadPoolExecutor(4) as pool:
        jobs = []
        for future in cf.as_completed([e.submit(select, t) for t in L]):
            v = future.result()
            if v:
                jobs.append(pool.submit(run, v))
        print(len(jobs), flush=True)
        for j in jobs:
            j.result()
    summary()
