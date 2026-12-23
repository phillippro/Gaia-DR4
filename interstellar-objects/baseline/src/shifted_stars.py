"""Paired local sky controls for chance repeats in the original scans."""

from scan import *

data = pd.read_csv(R / "star_windows.csv")
sample = pd.read_csv(R / "star_check.csv")
rows = []
for x in sample.itertuples():
    g = data[data.source_id == x.source_id]
    c = g.loc[g.transit_id == x.transit_id].iloc[0]
    g = g[np.abs(g.transit_id - x.transit_id) > 4e10]
    v = vec(g.ra_low_precision.values, g.dec_low_precision.values)
    u = vec(c.ra_low_precision, c.dec_low_precision)
    east = vec(c.ra_low_precision + 90, 0)
    north = np.cross(u, east)
    for radius in (0, 10, 20, 30):
        for k in range(16 if radius else 1):
            pa = k * np.pi / 8
            test = u + radius / 206264.806 * (east * np.sin(pa) + north * np.cos(pa))
            d = (
                np.linalg.norm(v - test / np.linalg.norm(test), axis=1).min(initial=1e3)
                * 206264.806
            )
            rows.append([x.source_id, x.transit_id, radius, k, d, int(d < 0.5)])
z = pd.DataFrame(
    rows,
    columns="source_id transit_id offset_arcsec direction nearest_arcsec matched".split(),
)
z.to_csv(R / "star_controls.csv", index=False)
print(z.groupby("offset_arcsec").matched.agg(["sum", "size", "mean"]))
