"""Compare statistics of the B1 amplitude distribution and bootstrap whole orbit blocks."""

from audit import *


def analyze(z, label, tab):
    contrasts = {}
    rows = []
    t = z.t.to_numpy()
    for group in ["grp", "cycle"]:
        w, proj = residuals(z, group)
        h = proj(z.h.to_numpy())
        a = w * h / (w @ (h * h))
        contrasts[group] = a
    models = []
    for r in tab.itertuples():
        dt = (t - r.tc + r.P * 0.5) % r.P - r.P * 0.5
        idx = np.abs(dt) < r.D_h / 48
        mu = np.sqrt(np.maximum(0, (1 - r.b**2) * (1 - (dt[idx] / (r.D_h / 48)) ** 2)))
        norm = 1 - r.u + r.u * np.sqrt(1 - r.b * r.b)
        profile = (1 - r.u + r.u * mu) / norm
        point = r.peak_phys + 1e6 * (r.R2 / r.R1) ** 2 * norm / (1 - r.u / 3)
        models.append(
            [
                w[idx] @ profile * np.array([r.peak_phys, point, r.peak_free])
                for w in contrasts.values()
            ]
        )
    arr = np.array(models)
    for k, group in enumerate(contrasts):
        for i, name in enumerate(["physical", "point", "free"]):
            a = arr[:, k, i]
            row = dict(sample=label, group=group, model=name, n=len(a), mean=a.mean())
            row.update(
                zip(
                    ["q025", "q16", "q50", "q84", "q975"],
                    np.quantile(a, [0.025, 0.16, 0.5, 0.84, 0.975]),
                )
            )
            rows.append(row)
            if i < 2:
                np.testing.assert_allclose(
                    a.mean(),
                    contrasts[group] @ z[["model", "point"][i]].to_numpy(),
                    atol=0.0001,
                )
    # Bootstrap with replacement at the orbit level, including sparsely sampled cycles.
    # The nuisance baselines are cycle-specific, so whole-block reweighting is exact.
    w, project = residuals(z, "cycle")
    h = project(z.h.to_numpy())
    y = project(z.y.to_numpy())
    k = pd.factorize(z.cycle)[0]
    q = np.bincount(k, w * h * y)
    den = np.bincount(k, w * h * h)
    rng = np.random.default_rng(52869343)
    arr = []
    for _ in range(20):
        reps = rng.integers(0, len(q), size=(1000, len(q)))
        a = q[reps].sum(axis=1)
        v = den[reps].sum(axis=1)
        arr.extend(a[v > 1e-15] / v[v > 1e-15])
    row = dict(
        sample=label,
        group="cycle",
        model="data_bootstrap",
        n=len(arr),
        mean=np.mean(arr),
    )
    row.update(
        zip(
            ["q025", "q16", "q50", "q84", "q975"],
            np.quantile(arr, [0.025, 0.16, 0.5, 0.84, 0.975]),
        )
    )
    rows.append(row)
    return rows


if __name__ == "__main__":
    tab = pd.read_csv(B1)
    rows = []
    for kind, label in [("", "direct"), ("sub", "sub_ref")]:
        rows.extend(analyze(template(read(STARS[0], kind), tab), label, tab))
    save("scale", rows)
    print(pd.DataFrame(rows).to_string(index=False))
