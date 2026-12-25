"""G 196-3 B. Independent Gaia test of the reported 228.46 +/-14 d period.

Zapatero Osorio et al. (2014), Sect. 5, Figs. 16-17. The fitted signal
is the G photocentre of B, in mas on the tangent plane. It need not
coincide with a near-IR photocentre or the motion of the barycentre.
"""
import numpy as np
from scipy.stats import f

from inventory import save
from orbits import calc_mass, design, scans, wave
from pair import absolute, relative

SID = "824017070904063488"
HOST = "824017070904063104"
P0 = 228.46
PLX = 46.06641748
NS = 8191


def sets():
    rel, X, _ = relative(SID)
    yield "B minus A", rel, X, np.arange(len(rel))
    yield ("B only", *absolute(SID, False))
    yield ("shared parallax", *absolute(SID))
    d = scans(HOST)
    yield "A only", d, design(d), np.arange(len(d))


def fit(model, d, X, ix, seed=1214):
    s = d.sigma.to_numpy()
    z = d.y.to_numpy() / s
    q = np.linalg.qr(X / s[:, None])[0]
    N = np.eye(len(s)) - q @ q.T
    y = N @ z
    chi = y @ y
    df = len(y) - q.shape[1]
    times = d.day.to_numpy()
    # Define a block by consecutive gaps shorter than 7 days, joining close
    # primary and secondary observations even in the non-differenced fit.
    order = np.argsort(times)
    b = np.r_[0, (np.diff(times[order]) >= 7).cumsum()][np.argsort(order)]
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1, 1], (b.max() + 1, NS))
    draws = (y / np.sqrt(N.diagonal()))[:, None] * signs[b]
    sub = d.iloc[ix]

    def regress(p, e=0.0, ph=0.0):
        o = N[:, ix] @ (wave(sub, p, e, ph) / s[ix, None])
        D = np.linalg.inv(o.T @ o)
        A = D @ o.T
        est = A @ y
        gain = est @ (o.T @ o) @ est
        std = (chi - gain) / (df - 4.0)
        pv = f.sf(gain / (4 * std), 4, df - 4)
        vcov = D * std
        ra = np.linalg.norm(est[:2])
        # Maximal coordinate amplitude in the 2D 95% linear ellipse, bounded
        # by triangle inequality. No fixed phase or inclination is imposed.
        lim = ra + np.sqrt(2 * f.ppf(0.95, 2, df - 4) * np.linalg.eigvalsh(vcov[:2, :2])[-1])
        axis = np.linalg.svd(est.reshape(2, 2), compute_uv=False)[0]
        bound = axis + np.sqrt(4 * f.ppf(0.95, 4, df - 4) * np.linalg.eigvalsh(vcov)[-1])
        return (
            dict(
                model=model,
                n=len(d),
                n_target=len(ix),
                groups=b.max() + 1,
                period_d=p,
                e=e,
                phase=ph,
                npar=q.shape[1],
                chi_null=chi,
                gain=gain,
                local_F_p=pv,
                east_mas=ra,
                north_mas=np.linalg.norm(est[2:]),
                axis_mas=axis,
                east_upper95=lim,
                axis_upper95=bound,
                assumed_host_mj=25 if model != "A only" else "",
                axis_upper95_mj=calc_mass(p, bound, 25, PLX) if model != "A only" else "",
            ),
            A,
            np.linalg.qr(o)[0],
        )

    per = np.unique(np.r_[np.linspace(P0 - 14, P0 + 14, 113), P0, 233.88, 222.0])
    info = []
    probes = []
    amps = []
    for p in per:
        u, a, U = regress(p)
        info.append(u)
        probes.extend(U.T)
        amps.extend(a[:2])
    chi_null = np.sum((np.asarray(probes) @ draws).reshape(len(per), 4, -1) ** 2, axis=1)
    amp_null = np.linalg.norm((np.asarray(amps) @ draws).reshape(len(per), 2, -1), axis=1)
    idx = np.flatnonzero(per == P0)[0]
    peak = np.argmax([r["gain"] for r in info])
    band_null = chi_null.max(axis=0)
    band_limit = np.quantile(amp_null.max(axis=0), 0.95) + max(r["east_mas"] for r in info)

    def pval(arr, y):
        return (1 + (arr >= y).sum()) / (1 + NS)

    ret = []
    for i, label in [(idx, "published"), (peak, "best in band")]:
        u = info[i]
        ret.append(
            dict(
                **u,
                selection=label,
                local_wild=pval(chi_null[i], u["gain"]),
                band_wild=pval(band_null, u["gain"]),
                east_noise95=np.quantile(amp_null[i], 0.95),
                east_band_upper95_wild=band_limit,
                east_upper95_band_max=max(t["east_upper95"] for t in info),
                axis_upper95_band_max=max(t["axis_upper95"] for t in info),
                draws=NS
            )
        )
    for p in (445.0, 456.92):
        u, a, U = regress(p)
        ret.append(
            dict(
                **u,
                selection="long timescale check",
                local_wild=pval(np.sum((U.T @ draws) ** 2, axis=0), u["gain"]),
                draws=NS
            )
        )
    # Free eccentric anomalies. Each cell only a descriptive sensitivity.
    sens = []
    for e in (0.3, 0.6, 0.85):
        group = [
            regress(p, e, phase)[0]
            for p in np.linspace(P0 - 14, P0 + 14, 29)
            for phase in np.arange(16) / 16
        ]
        sens.append(
            dict(
                model=model,
                e=e,
                grid=len(group),
                maximum_axis95_mas=max(r["axis_upper95"] for r in group),
                maximum_east95_mas=max(r["east_upper95"] for r in group),
                best_local_p=min(r["local_F_p"] for r in group),
            )
        )
    return ret, info, sens


def run():
    rows = []
    grid = []
    checks = []
    for args in sets():
        r, g, c = fit(*args)
        rows.extend(r)
        grid.extend(g)
        checks.extend(c)
        print(r[0])
    save("results/g196_fixed.csv", rows)
    save("results/g196_grid.csv", grid)
    save("results/g196_ecc.csv", checks)


if __name__ == "__main__":
    run()
