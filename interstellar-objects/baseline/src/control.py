from ground import *
from scipy.stats import qmc


def run_item(item):
    sid, cat, name, station, night, xyz = item
    mid, F, obs, ref = make(sid)
    gr = rows(
        xyz[:, 0] - mid,
        xyz[:, 1:4],
        xyz[:, 4:7],
        F,
        np.tile(np.eye(2) * 800**2, (len(xyz), 1, 1)),
    )
    out = []
    for dx, dy in [(120, 0), (-120, 0), (0, 120), (0, -120)]:
        g = gr.copy()
        g[:, 4:6] += np.array([dx, dy]) * 1000
        z = opt(np.vstack((obs, g)), ref)
        out.append(
            [
                sid,
                cat,
                name,
                station,
                night,
                dx,
                dy,
                z[0] / (2 * (len(obs) + len(g)) - 6),
            ]
        )
    return out


if __name__ == "__main__":
    init()
    g = pd.read_parquet("cache/local.parquet")
    items = []
    for (sid, c, t, s, k), f in g.groupby(
        ["source_id", "cat", "tag", "station", "night"]
    ):
        if len(f) < 2 or np.ptp(f.t.values) * 1440 < 3:
            continue
        items.append(
            (sid, c, t, s, k, f[["tdb", "ox", "oy", "oz", "ux", "uy", "uz"]].to_numpy())
        )
    with mp.get_context("fork").Pool(5) as pool:
        out = [
            z
            for records in pool.imap_unordered(run_item, items, chunksize=8)
            for z in records
        ]
    a = pd.DataFrame(
        out,
        columns="source_id cat tag station night east_arcsec north_arcsec chi2_dof".split(),
    )
    a.to_csv(R / "offset_controls.csv.gz", index=False)
    print(a.groupby("cat").chi2_dof.agg(["size", "min"]))
    print(a[a.chi2_dof < 3].to_string(index=False))
