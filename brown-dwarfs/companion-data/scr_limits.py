"""Timing sensitivity of the 149 d prediction and fixed-period astrometric bounds."""
import numpy as np
from scipy.optimize import minimize

from inventory import save
from orbit_bounds import orientations, support
from orbits import calc_mass, xy
from scr_analysis import candidates
from scr_orbit import SEEDS, records
from scr_search import HOST, PLX, design, project, setup
from scr_visual import Visual


def upper(X, y, v, corr, p):
    b, _, lower, high = support(X, y, v, corr)
    return dict(
        axis_fit=np.linalg.norm(b.reshape(2, 2), 2),
        gain=np.sum((X @ b) ** 2),
        axis_lo=lower,
        axis_99=high,
        grid_error=high - lower,
        mass_99_45=calc_mass(p, high, HOST, PLX),
        mass_99_75=calc_mass(p, high, 75.0, PLX),
        condition=np.linalg.cond(X),
    )


def bound():
    n = 96
    v = orientations(n)
    corr = 1.0 / np.cos(0.5 * np.pi / n) ** 2
    result = []
    periods = [
        10.0,
        15.0,
        20.0,
        30.0,
        45.0,
        60.0,
        72.13993511073494,
        90.0,
        100.0,
        120.0,
        149.6508055,
        180.0,
        240.0,
        300.0,
    ]
    for name in (
        "joint",
        "original",
        "remove transit",
        "image errors doubled",
        "all unblended",
        "q=0.53 and B drift",
    ):
        m, r = setup(name)
        L, *args = project(m, r)
        xs = design(*args, 1.0 / np.array(periods))
        for p, x in zip(periods, xs):
            a = upper(L @ x, r["z"], v, corr, p)
            result.append(dict(variant=name, day=p, angular_grid=n, **a))
            if name == "joint":
                print(p, round(a["axis_99"], 3), round(a["mass_99_45"], 2), flush=True)
    save("results/scr_bounds.csv", result)


def derivative(visual, r):
    h = r["theta"]
    cols = [visual.matrix(h)]
    for j, step in enumerate([1.0e-4, 1.0e-6, 1.0e-5]):
        v = np.eye(3)[j] * step
        cols.append((visual.matrix(h + v) - visual.matrix(h - v)) @ r["b"] / (2.0 * step))
    return np.linalg.qr(np.column_stack(cols))[0]


def timing():
    cand = next(a for a in candidates() if a["window"] == "short")
    p0, e, ph = [float(cand[k]) for k in ("grid_day", "ecc", "phase")]
    df = (1.0 - 1.0 / 300.0) / (int(cand["grid_size"]) - 1)
    c = np.array([float(cand[k]) for k in "AFBG"])
    m, r = setup("joint")
    im = Visual(records())
    ir = im.best([SEEDS[i] for i in (0, 1, 3, 4, 6, 8)])
    q = derivative(im, ir)
    u = im.data - im.matrix(ir["theta"]) @ ir["b"]
    L, t, ex, ny, old = project(m, r)
    n = m.n * 2
    nz = np.flatnonzero(m.host)
    iid = np.arange(len(nz) - n, len(nz))
    assert np.allclose(t[iid], im.t)
    pair = L.T @ L, L.T @ r["z"]
    ii = im.W - q @ (q.T @ im.W)
    visual = ii.T @ ii, ii.T @ u
    half = (1.0 / (1.0 / p0 + 0.5 * df), 1.0 / (1.0 / p0 - 0.5 * df))
    trial = np.linspace(-0.5, 0.5, 101)
    phases = np.linspace(-0.5, 0.5, 161)
    pr, dp = np.meshgrid(1.0 / (1.0 / p0 + df * trial), ph + phases, indexing="ij")
    day, phi = pr.ravel()[:, None], dp.ravel()[:, None]
    x, y = xy(t[None, :], day, e, phi)
    k0, k1 = np.polynomial.legendre.leggauss(8)
    for j in np.flatnonzero(old):
        a, b = xy(t[j] + 0.5 * k0, day, e, phi)
        x[:, j] = a @ (k1 * 0.5)
        y[:, j] = b @ (k1 * 0.5)
    w = x * (ex * c[0] + ny * c[2]) + y * (ex * c[1] + ny * c[3])
    v = w.reshape(pr.shape + (len(t),))[50, 80]
    assert np.allclose(v, m.fixed(p0, e, ph, c)[nz])
    surfaces = []
    summaries = []
    for label, (matrix, vector), signals in [
        ("joint", pair, w),
        ("imaging only", visual, w[:, iid]),
    ]:
        cost = (np.sum((signals @ matrix) * signals, axis=1) - 2.0 * (signals @ vector)).reshape(
            pr.shape
        )
        for j in range(len(trial)):
            surfaces.append(
                dict(
                    data=label,
                    period=pr[j, 0],
                    at_phase=cost[j, 80],
                    near_phase=np.min(cost[j, 70:91]),
                    any_phase=np.min(cost[j, :]),
                )
            )

        def fit(params):
            p = 1.0 / (1.0 / p0 + params[0] * df)
            f = ph + params[1]
            shift = m.fixed(p, e, f, c)
            if label == "joint":
                a = m.fit(r["theta"], offset=shift)
                assert a["ok"]
                return a["chi"] - r["chi"]
            a = im.fit(ir["theta"], im.W @ shift[-n:])
            assert a["success"]
            return a["chi"] - ir["chi"]

        for what, j0, j1 in [("half cell", 70, 91), ("free phase", 0, 161)]:
            i, j = np.unravel_index(cost[:, j0:j1].argmin(), cost[:, j0:j1].shape)
            j += j0
            opt = minimize(
                fit,
                [trial[i], phases[j]],
                method="Nelder-Mead",
                bounds=[(-0.5, 0.5), (phases[j0], phases[j1 - 1])],
                options=dict(xatol=0.0001, fatol=0.0001, maxiter=130),
            )
            assert opt.success
            value = fit([0.0, 0.0])
            bestday = 1.0 / (1.0 / p0 + opt.x[0] * df)
            summaries.append(
                dict(
                    data=label,
                    window=what,
                    base_day=p0,
                    base_phase=ph,
                    lo=half[0],
                    hi=half[1],
                    delta_fixed=value,
                    phase_radius=phases[j1 - 1],
                    linear_min=cost[i, j],
                    delta_near=opt.fun,
                    best_p=bestday,
                    best_phase=(ph + opt.x[1]) % 1.0,
                    steps=opt.nfev,
                )
            )
            print(label, what, bestday, ph + opt.x[1], opt.fun, flush=True)
    save("results/scr_timing.csv", summaries)
    save("results/scr_timing_profile.csv", surfaces)


if __name__ == "__main__":
    bound()
    timing()
