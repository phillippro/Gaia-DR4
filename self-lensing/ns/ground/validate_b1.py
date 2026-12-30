"""Stress tests of the largest positive ground score. The B1 ephemeris is fixed externally."""

from ground import *

row = next(targets().query("source_id == @TIC5").itertuples())
z, _ = source(row, "ASAS-SN")
z = z.sort_values("t").reset_index(drop=True)
x, _ = orbits(row)
t = z.t.to_numpy()
p0 = np.median(x[:, 0])
tc = np.median(x[:, 1])
h, _ = overlap(x, t)
y = z.y.to_numpy()
w = 1 / z.sigma.to_numpy() ** 2
dt = (t - tc + p0 / 2) % p0 - p0 / 2
ng = np.floor(t).astype(int)
phase = 2 * np.pi * dt / p0


def evaluate(template, sub=None, group=None, harmonics=False):
    if sub is None:
        sub = np.ones(len(z), bool)
    if group is None:
        group = z.grp
    g = pd.factorize(group[sub])[0]
    wt = w[sub]

    def center(b):
        return b - (np.bincount(g, wt * b) / np.bincount(g, wt))[g]

    a = center(template[sub])
    b = center(y[sub])
    if harmonics:
        X = np.stack(
            [center(f(k * phase[sub])) for k in [1, 2, 3] for f in (np.sin, np.cos)],
            axis=1,
        )
        a, b = (
            v - X @ np.linalg.solve(X.T @ (wt[:, None] * X), X.T @ (wt * v))
            for v in (a, b)
        )
    den = wt @ (a * a)
    if den < 1e-15:
        return np.nan, np.nan, np.nan
    c = np.bincount(pd.factorize(ng[sub])[0], weights=wt * a * b / den)
    return c.sum(), np.linalg.norm(c), c.sum() / np.linalg.norm(c)


rows = []


def report(name, sub=None, group=None, harmonics=False):
    if sub is None:
        sub = np.ones(len(z), bool)
    A, S, Z = evaluate(h, sub, group, harmonics)
    rows.append(
        dict(
            test=name,
            n=sub.sum(),
            n_p50=(h[sub] >= 0.5).sum(),
            n_days_p50=len(set(ng[sub][h[sub] >= 0.5])),
            A_ppm=A,
            noise_scale_ppm=S,
            z=Z,
        )
    )


report("all")
for b in sorted(z.band.unique()):
    report("band_" + b, (z.band == b).to_numpy())
med_t = np.median(t)
report("first_half", t < med_t)
report("last_half", t >= med_t)
report("three_harmonics", harmonics=True)
report("quality_zero", (z.quality == 0).to_numpy())
for field in z.field.unique():
    report(field, (z.field == field).to_numpy())
w0 = w.copy()
w[:] = 1.0
report("equal_weights")
w = w0
bins = []
for k in range(-6, 7):
    m = (dt * 24 >= k * 1.5 - 0.75) & (dt * 24 < k * 1.5 + 0.75)
    a, b, c = evaluate(m.astype(float))
    bins.append(
        dict(
            mid_h=1.5 * k,
            n=m.sum(),
            n_days=len(set(ng[m])),
            A_ppm=a,
            null_scale_ppm=b,
            z=c,
        )
    )
pd.DataFrame(bins).to_csv(BASE / "B1_profile.csv", index=False, float_format="%.9g")
for scale in [365.25, 90.0, 30.0, 10.0, 4.0, 2.0]:
    report(
        "blocks_" + str(scale) + "d",
        group=z.grp + "_" + np.floor((t + 0.5) / scale).astype(int).astype(str),
    )
for camera in sorted({g.split("_")[-2] for g in z.grp.unique()}):
    report("camera_" + camera, z.grp.str.contains("_" + camera + "_").to_numpy())
loo = np.array([evaluate(h, ng != night) for night in np.unique(ng[h >= 0.1])])
for label, i in [
    ("weakest", np.argmin(loo[:, 2])),
    ("strongest", np.argmax(loo[:, 2])),
]:
    report("leave_one_day_out_" + label, ng != np.unique(ng[h >= 0.1])[i])
# Compare with trial phase shifts. Same 160-draw subsample at each phase.
x0 = x[np.random.default_rng(52869343).choice(len(x), size=160, replace=False)]
shifts = []
for f in np.arange(500) / 500:
    if f > 0 and min(f, 1 - f) < 0.02:
        continue
    trial = x0.copy()
    trial[:, 1] += f * trial[:, 0]
    template, _ = overlap(trial, t)
    shifts.append(
        (
            f,
            evaluate(template)[2],
            evaluate(
                template,
                group=z.grp + "_" + np.floor((t + 0.5) / 30).astype(int).astype(str),
            )[2],
        )
    )
a = np.asarray(shifts)
for name, i in [("all", 1), ("blocks_30.0d", 2)]:
    r = next(r for r in rows if r["test"] == name)
    r.update(
        phases=len(shifts) - 1,
        subsample_z=a[0, i],
        n_larger=int(np.count_nonzero(a[1:, i] >= a[0, i])),
        placebo_p=float(np.mean(a[:, i] >= a[0, i])),
    )
d = pd.DataFrame(rows)
d.to_csv(BASE / "B1_validation.csv", index=False, float_format="%.9g")
print(d.to_string())
