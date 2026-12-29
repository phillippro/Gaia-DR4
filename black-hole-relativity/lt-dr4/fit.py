import numpy as np, pandas as pd
from fetch import ids
from scipy.optimize import least_squares


def arr(x):
    return np.fromstring(
        str(x).strip("()").replace("true", "1").replace("false", "0"), sep=","
    )


def al(j):
    rows = []
    for r in pd.read_csv(f"{j}EPOCH_ASTROMETRY.csv").itertuples():
        y, e, t, a, u = map(
            arr,
            [
                r.centroid_pos_al,
                r.centroid_pos_error_al,
                r.obs_time_tcb,
                r.scan_pos_angle,
                r.used_by_agis_al,
            ],
        )
        good = (u == 1) & np.isfinite(y + e + t + a) & (e > 0)
        if not good.any():
            continue
        w = e[good] ** -2
        t, a, y = [np.average(v[good], weights=w) for v in [t, a, y]]
        rows.append(
            [
                3652.5 + (t + r.obs_time_bary_corr) / 8.64e13,
                np.deg2rad(a),
                r.parallax_factor_al,
                y,
                np.sqrt(1 / w.sum() + 0.04**2),
                good.sum(),
            ]
        )
    return np.array(rows).T


period = {27: 1.312538, 4: 1.877802, 32: 3.9614}


def base(j):
    t, a, f, y, s, n = al(j)
    x, z = np.sin(a), np.cos(a)
    b = np.array([x, z, x * (t - 6391.875) / 365.25, z * (t - 6391.875) / 365.25, f]).T
    return t, x, z, b, y, s, n


def ls(b, y, s):
    c = np.linalg.lstsq(b / s[:, None], y / s, rcond=None)[0]
    return c, np.sum(((y - b @ c) / s) ** 2)


if __name__ == "__main__":
    for j, p in period.items():
        t, x, z, b, y, s, n = base(j)
        h = 2 * np.pi * t / p
        A = np.column_stack(
            [b, x * np.cos(h), z * np.cos(h), x * np.sin(h), z * np.sin(h)]
        )
        c, v = ls(A, y, s)
        print(
            j,
            len(t),
            sum(n),
            t.min(),
            t.max(),
            c,
            ls(b, y, s)[1],
            v,
            np.linalg.svd(c[5:].reshape(2, 2), compute_uv=False),
        )


def rv(j):
    d = pd.read_csv(f"{j}EPOCH_PARAMETERS_RVS_SINGLE.csv")
    t = d.obs_time_rv.to_numpy() + 3652.5
    y = d.radial_velocity.to_numpy()
    s = np.hypot(d.radial_velocity_error.to_numpy(), 12)
    good = np.isfinite(y + s + t)
    h = 2 * np.pi * (t - 6400) / period[j]
    A = np.array([np.ones(len(t)), np.cos(h), np.sin(h)]).T

    def fit(g):
        r = least_squares(
            lambda c: ((y - A @ c) / s)[g],
            np.linalg.lstsq(A[g], y[g], rcond=None)[0],
            loss="cauchy",
            f_scale=2,
        )
        return np.array([r.x[0], np.linalg.norm(r.x[1:]), np.arctan2(r.x[2], r.x[1])])

    c = fit(good)
    f = pd.read_csv(f"{j}EPOCH_SPECTRUM_RVS.csv")
    v = np.arange(-650, 651, 2)
    lam = 846 + np.arange(961) * 0.025
    template = sum(
        w
        * np.exp(
            -0.5 * ((lam[None, :] - l * (1 + v[:, None] / 299792.458)) / 0.07) ** 2
        )
        for w, l in zip([0.55, 1, 0.84], [850.036, 854.444, 866.452])
    )
    flux = np.array([arr(a) for a in f.flux])
    mask = np.isfinite(flux)
    score = (
        np.nan_to_num(1 - flux)
        @ template.T
        / np.sqrt(np.maximum(mask @ (template**2).T, 1))
    )
    best = v[score.argmax(1)]
    hr = 2 * np.pi * (f.obs_time_rv.values + 3652.5 - 6400) / period[j]

    def line(par):
        return par[0] + par[1] * np.cos(hr - par[2])

    r = least_squares(lambda z: line(z) - best, c, loss="cauchy", f_scale=25)
    g = good.copy()
    g[good] = np.abs(y[good] - c[0] - c[1] * np.cos(h[good] - c[2])) < 3 * s[good]
    cv = np.linalg.inv((A[g].T / s[g] ** 2) @ A[g]) * max(
        1, np.mean(((y[g] - c[0] - c[1] * np.cos(h[g] - c[2])) / s[g]) ** 2)
    )
    counts = [
        len(d),
        good.sum(),
        d.rv_validity_flag.sum(),
        g.sum(),
        len(f),
        sum(abs(line(r.x) - best) < 50),
    ]
    print(
        j,
        counts,
        "RVS",
        c,
        "Ca",
        r.x,
        "valid",
        fit(d.rv_validity_flag.to_numpy()) if d.rv_validity_flag.sum() else "-",
    )
    pd.DataFrame(
        dict(
            time=t,
            phase=(h - c[2]) % (2 * np.pi),
            rv=y,
            err=s,
            valid=d.rv_validity_flag,
            keep=g,
        )
    ).merge(
        pd.DataFrame(dict(time=f.obs_time_rv.values + 3652.5, Ca=best)), how="outer"
    ).to_csv(
        f"rv{j}.csv", index=False
    )
    return c, cv, counts, r.x, g, t, s


if __name__ == "__main__":
    for j in ids:
        rv(j)
