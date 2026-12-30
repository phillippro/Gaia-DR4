"""Project physical B1 model draws onto the *same* ASAS-SN box coefficient.
Treat per-exposure midpoints as instantaneous. No ASAS-SN passband re-fit.
"""

from ground import *


def estimate():
    tab = pd.read_csv(B1)
    row = next(targets().query("source_id==@TIC5").itertuples())
    z, _ = source(row, "ASAS-SN")
    x, _ = orbits(row)
    t = z.t.to_numpy()
    h, _ = overlap(x, t)
    w = 1 / z.sigma.to_numpy() ** 2
    group = pd.factorize(z.grp)[0]

    def residual(y):
        return (
            y
            - (np.bincount(group, weights=w * y) / np.bincount(group, weights=w))[group]
        )

    g = residual(h)
    a = w * g / (w @ (g * g))
    A = a @ z.y.to_numpy()
    night = np.unique(np.floor(t), return_inverse=True)[1]
    groups = np.bincount(night, weights=a * residual(z.y.to_numpy()))
    sigma = np.linalg.norm(groups)
    fits = []
    for k, r in enumerate(tab.itertuples()):
        p = x[k]
        dt = (t - p[1] + p[0] / 2) % p[0] - p[0] / 2
        sel = np.abs(dt) < 0.5 * r.D_h / 24.0
        mu = np.sqrt(np.maximum(0, 1 - r.b * r.b - (dt[sel] / p[3]) ** 2))
        f = (1 - r.u + r.u * mu) / (1 - r.u + r.u * np.sqrt(1 - r.b**2))
        point = r.peak_phys + 1e6 * (r.R2 / r.R1) ** 2 * (
            1 - r.u + r.u * np.sqrt(1 - r.b**2)
        ) / (1 - r.u / 3)
        fits.append((a[sel] @ f) * np.array([r.peak_phys, point, r.peak_free]))
    # Bootstrap complete days by reweighting the day-cluster estimating equations.
    # Recalculate nuisance offsets in each resampled dataset.
    rng = np.random.default_rng(871)
    val = z.y.to_numpy()
    gr = int(group.max()) + 1

    def add(f):
        return np.bincount(
            group + gr * night, weights=w * f, minlength=gr * (1 + max(night))
        ).reshape(-1, gr)

    metrics = np.stack(
        [add(q) for q in [np.ones(len(h)), h, val, h * h, h * val]], axis=-1
    ).reshape(1 + max(night), -1)
    draws = []
    for _ in range(40):
        weights = rng.multinomial(
            len(metrics), np.ones(len(metrics)) / len(metrics), size=250
        )
        s, sh, sy, shh, shy = (weights @ metrics).reshape(250, gr, 5).transpose(2, 0, 1)
        draws.extend(
            (shy - sh * sy / np.maximum(s, 1e-24)).sum(1)
            / (shh - sh * sh / np.maximum(s, 1e-24)).sum(1)
        )
    rows = []
    for lab, y in zip(
        ["ASAS_day_bootstrap", "B1_physical", "B1_no_occultation", "B1_free"],
        [draws, *np.array(fits).T],
    ):
        rows.append(
            dict(
                model=lab,
                n=len(y),
                q025=np.quantile(y, 0.025),
                q16=np.quantile(y, 0.16),
                q50=np.median(y),
                q84=np.quantile(y, 0.84),
                q975=np.quantile(y, 0.975),
                A_obs=A,
                night_scale=sigma,
            )
        )
    print(pd.DataFrame(rows))
    pd.DataFrame(rows).to_csv(BASE / "B1_scale.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    estimate()
