"""Two-star comparison for the fixed B1 phase. Uses the same archived camera and exposure."""

from ground import *

row = next(targets().query("source_id == @TIC5").itertuples())
z, _ = source(row, "ASAS-SN")
x, _ = orbits(row)
t = z.t.to_numpy()
h, _ = overlap(x, t)
w = 1 / z.sigma.to_numpy() ** 2
Y = [z.y.to_numpy()]
labels = ["target"]
meta = []
join_cols = ["camera", "field", "image_num"]
for star in [113363475, 113363109]:
    url = V3 + str(star) + "/lc?format=csv"
    path, _ = get(f"c{star}.csv", url)
    d = pd.read_csv(path, comment="#")
    d = d[(d.quality & 0x617) == 0].copy()
    groups = d.groupby(["camera", "field", "band", "aperture"])
    med = groups.flux.transform("median")
    d["resid"] = 1.0e6 * (d.flux / med - 1)
    s = (
        d.resid.abs()
        .groupby([d.camera, d.field, d.band, d.aperture])
        .transform("median")
        * 1.4826
    )
    d = d[d.resid.abs() < 7 * np.maximum(s, d.flux_err / med * 1.0e6)]
    q = z.merge(
        d[join_cols + ["resid", "bjd"]], on=join_cols, how="left", validate="one_to_one"
    )
    assert np.nanmax(abs(q.bjd - 2457000 - q.t)) < 2 / 86400
    Y.append(q.resid.to_numpy())
    labels.append(str(star))
    meta.append(dict(url=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest()))

Y = np.asarray(Y).T
ok = np.isfinite(Y).all(1)
t, h, w, Y = t[ok], h[ok], w[ok], Y[ok]
k = pd.factorize(z.grp.values[ok])[0]
night = pd.factorize(np.floor(t))[0]


def center(v):
    return v - (np.bincount(k, w * v) / np.bincount(k, w))[k]


def fit(label, a, b):
    u = w * a * b / (w @ (a * a))
    sums = np.bincount(night, weights=u)
    return dict(
        name=label,
        n=len(w),
        n_p50=(h >= 0.5).sum(),
        A_ppm=u.sum(),
        noise_scale_ppm=np.linalg.norm(sums),
        z=u.sum() / np.linalg.norm(sums),
    )


a = center(h)
Y = np.stack([center(v) for v in Y.T], axis=1)
rows = [fit(name, a, b) for name, b in zip(labels, Y.T)]
for r, meta0 in zip(rows[1:], meta):
    r.update(meta0)
C = Y[:, 1:]


def project(v):
    return v - C @ np.linalg.solve(C.T @ (w[:, None] * C), C.T @ (w * v))


rows.append(fit("target_given_controls", project(a), project(Y[:, 0])))
out = pd.DataFrame(rows)
out.to_csv(BASE / "B1_nearby.csv", index=False, float_format="%.9g")
print(out.to_string())
