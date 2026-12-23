from scan import *
from scipy.spatial import cKDTree

w = pd.read_csv(R / "coverage.csv")
near = pd.read_csv(R / "nearest_af.csv")
near = near[near.sep < 10].copy()
n = vec(near.ra_low_precision.values, near.dec_low_precision.values)
res = []
from snapshot import frames

for a in frames():
    for j, z in a.groupby("wid"):
        tree = cKDTree(vec(z.ra_low_precision.values, z.dec_low_precision.values))
        dist, ii = tree.query(n)
        for l in np.flatnonzero(dist < np.radians(1.2 / 3600)):
            r = near.iloc[l]
            s = z.iloc[ii[l]]
            if j != r.wid:
                res.append(
                    (
                        near.transit_id.iloc[l],
                        int(r.wid),
                        r.sep,
                        r.approx_g,
                        j,
                        dist[l] * 206264.8,
                        s.approx_g,
                    )
                )
v = pd.DataFrame(
    res, columns="transit_id wid target_sep G repeat_wid repeat_sep repeat_G".split()
)
v.to_csv(R / "recurrence.csv", index=False)
print(v[v.target_sep < 5].to_string(index=False))
print(v[v.wid == 6].to_string(index=False))
