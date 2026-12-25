"""Wide-pair drift, shared visit errors and dark-mass limits on large signals.

These selected-object fits compare hypotheses using the same observations.
They do not extend the false-alarm calibration to eccentric trials.
"""

from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from epochs import EPOCH, blocks, design
from harmonics import geometry, project, rotate
from j1726 import J17, PRIMARY, crowded, source
from long_checks import J05, J19
from search import angular, dark_mass, orbit_xy, reflex

TURN = 2.0 * np.pi
HOST = 13.0 / 0.3
GEN = np.array([[0.0, -1.0], [1.0, 0.0]])


def wide_accel(separation_arcsec, plx, solar_masses=1.0):
    """Maximum sky-plane acceleration in mas/year^2 at projected separation."""
    au = 1000.0 * separation_arcsec / plx
    return TURN ** 2 * solar_masses * plx / au ** 2


def setup(v, plx, order=1, fixed=True, scan=False, rho=0.0):
    """Whiten and project the wide motion, optional parallax and scan terms."""
    x = design(v, order, harmonics=scan)
    t = v.day.to_numpy() - EPOCH
    y = v.y.to_numpy()
    if scan:
        psi = np.arctan2(v.u, v.v)
        x = np.column_stack([x, np.cos(5 * psi), np.sin(5 * psi)])
    if fixed:
        x = np.delete(x, 4, axis=1)
        y = y - plx * v.pf.to_numpy()
    labels = blocks(t)
    corr = (1 - rho) * np.eye(len(v)) + rho * (labels[None, :] == labels[:, None])
    w = np.linalg.inv(np.linalg.cholesky(corr)) / v.sigma.to_numpy()[None, :]
    q, r = np.linalg.qr(w @ x)
    projector = w - q @ (q.T @ w)
    z = projector @ y
    return SimpleNamespace(
        t=t,
        span=np.ptp(t),
        n=len(t),
        x=x,
        y=y,
        projector=projector,
        beta=np.linalg.solve(r, q.T @ w),
        uv=v[["u", "v"]].to_numpy().T,
        z=z,
        chi2=z @ z,
        fixed=fixed,
        order=order,
        plx=plx,
        df=len(t) - x.shape[1],
    )


def evaluate(h, state, full=False):
    """Optimise in frequency times baseline and in units of the maximum axis.

    state = [T/P, axis fraction, cos(i), node, argument, (e, periastron phase)].
    The last two elements are absent for a circular fit. All angles are radians.
    """
    f, ratio, c, node, phase = state[:5]
    e, p0 = state[5:] if len(state) == 7 else (0.0, 0.0)
    p = h.span / f
    cap = reflex(p, 13.0, HOST, h.plx)
    axis = ratio * cap
    a = project(axis, c, node, phase).reshape(2, 2)
    u, v = orbit_xy(h.t + EPOCH, p, e, p * (p0 % TURN) / TURN)
    signal = np.stack([u, v])
    predict = np.einsum("ij,ij->j", h.uv, a @ signal)
    r = h.z - h.projector @ predict
    if full:
        b = h.beta @ (h.y - predict)
        offset = 4 if h.fixed else 5
        acc = 2 * np.linalg.norm(b[offset : offset + 2]) if h.order >= 2 else 0.0
        rv = (
            TURN * 149597870.7 * axis * np.sqrt((1.0 - c * c) / (1.0 - e * e)) / (h.plx * p * 86400)
        )
        cond = dark_mass(p, axis, 50.0, h.plx)
        return dict(
            day=p,
            axis_mas=axis,
            cos_i=c,
            ecc=e,
            peri_days=(p0 % TURN) * p / TURN,
            plx_mas=h.plx if h.fixed else b[4],
            pmra=b[2],
            pmdec=b[3],
            chi2=r @ r,
            gain=h.chi2 - r @ r,
            accel_masyr2=acc,
            axis_ratio=ratio,
            dark_for_50_mj=cond,
            rv_kms=rv,
            sep_for_50_mas=axis * (50.0 + cond) / cond if cond > 0 else np.nan,
            period_edge=min(p - 300.0, h.span - p) < 0.1,
            ecc_edge=e > 0.8999,
            A=a[0, 0],
            F=a[0, 1],
            B=a[1, 0],
            G=a[1, 1],
        )
    root = np.sqrt(1 - e * e)
    sine = v / root
    vel = np.vstack([-sine, root * (u + e)]) / (1.0 - e * (u + e))
    grad = -h.uv * (h.projector.T @ r)
    dot = lambda a: np.sum(grad * a)
    vector = [
        dot(a @ (vel * (TURN * h.t / h.span) - (2.0 / (3 * f)) * signal)),
        dot(cap * rotate(node) @ np.diag([1.0, c]) @ rotate(phase) @ signal),
        dot(axis * rotate(node) @ np.diag([0.0, 1.0]) @ rotate(phase) @ signal),
        dot(GEN @ a @ signal),
        dot(a @ GEN @ signal),
    ]
    if len(state) == 7:
        diff = vel * sine + np.vstack([-np.ones(h.n), -e * sine / root])
        vector.extend([dot(a @ diff), -dot(a @ vel)])
    return 0.5 * (r @ r), np.array(vector)


def grid(h):
    """Search the full one-cycle interval for circular and eccentric seeds."""
    base = np.linspace(1.0, h.span / 300.0, int(np.ceil((h.span / 300.0 - 1.0) * 32)) + 1)
    out = []
    for ecc in [0.0, 0.3, 0.6, 0.83]:
        phase = np.zeros(1) if not ecc else TURN * np.arange(16) / 16.0
        f, x = np.meshgrid(base, phase)
        f, x = f.ravel(), x.ravel()
        p = h.span / f
        u, v = orbit_xy(h.t[None, :] + EPOCH, p[:, None], ecc, (p * x / TURN)[:, None])
        a, b = h.uv
        w = h.projector @ np.stack([u * a, v * a, u * b, v * b], axis=2)
        wt = w.transpose(0, 2, 1)
        signal = wt @ h.z
        coeff = np.linalg.solve(wt @ w, signal[:, :, None])[:, :, 0]
        size = angular(coeff)
        gain = (coeff * signal).sum(axis=1)
        ratio = size / reflex(p, 13.0, HOST, h.plx)
        scale = np.minimum(1.0, 1 / np.maximum(ratio, 1.0e-15))
        saturated = gain * scale * (2.0 - scale)
        out.append(
            SimpleNamespace(
                e=ecc, f=f, phase=x, coeff=coeff, gain=gain, scaled=saturated, ratio=ratio
            )
        )
    return out


def seeds(trials, limited, eccentric):
    for g in trials:
        if g.e > 0 and not eccentric:
            continue
        ranking = g.scaled if limited else g.gain
        keep = np.ones(len(ranking), bool)
        for _ in range(4 if g.e else 5):
            if not keep.any():
                break
            ix = int(np.where(keep, ranking, -np.inf).argmax())
            axis, c, node, phase = geometry(g.coeff[ix])
            cap = 1.0 if limited else 50.0
            guess = [g.f[ix], min(g.ratio[ix], cap), np.clip(c, -1, 1), node, phase]
            if eccentric:
                guess.extend([g.e, g.phase[ix]])
            yield guess
            keep &= (abs(g.f - g.f[ix]) > 0.40) | (np.cos(g.phase - g.phase[ix]) < 0.45)


def optimize(h, trials, limited, eccentric):
    bounds = [
        (1.0, h.span / 300.0),
        (0.0, 1.0 if limited else 50.0),
        (-1.0, 1.0),
        (-8 * TURN, 8 * TURN),
        (-8 * TURN, 8 * TURN),
        (0.0, 0.90),
        (-8 * TURN, 8 * TURN),
    ]
    candidates = []
    for seed in seeds(trials, limited, eccentric):
        opt = minimize(
            lambda z: evaluate(h, z),
            seed,
            jac=True,
            bounds=bounds[: len(seed)],
            method="L-BFGS-B",
            options={"maxiter": 800, "maxls": 60, "ftol": 1.0e-12},
        )
        if opt.success:
            candidates.append(opt)
    if not candidates:
        raise ArithmeticError("No acceptable constrained orbit")
    chosen = min(candidates, key=lambda q: q.fun)
    record = evaluate(h, chosen.x, True)
    if not limited and record["axis_ratio"] >= 49.99:
        raise ValueError("Artificial upper bound reached")
    return record


def estimate(v, plx, separation, sid, name):
    assumptions = [
        ("quadratic", 2, True, False, 0.0),
        ("linear", 1, True, False, 0.0),
        ("linear free parallax", 1, False, False, 0.0),
        ("linear scan", 1, True, True, 0.0),
        ("linear correlated", 1, True, False, 0.6),
        ("linear scan correlated", 1, True, True, 0.6),
    ]
    rows = []
    for label, k, fixed, scan, rho in assumptions:
        h = setup(v, plx, k, fixed, scan, rho)
        trials = grid(h)
        for limited in [False, True]:
            for eccentric in (False, True):
                rec = optimize(h, trials, limited, eccentric)
                rows.append(
                    dict(
                        source_id=sid,
                        name=name,
                        variant=label,
                        bound=limited,
                        kepler=eccentric,
                        visit_rho=rho,
                        n=len(v),
                        assumed_plx=plx,
                        chi2_null=h.chi2,
                        projected_au=1000.0 * separation / plx,
                        max_accel_one_solar=wide_accel(separation, plx),
                        **rec
                    )
                )
        print("Physical orbit", name, label, flush=True)
    return pd.DataFrame(rows)


def compare(root, out, meta, samples):
    d, _, _, plx = source(root)
    card = crowded(root, d)[0].set_index("source_id").loc[PRIMARY]
    result = [estimate(d, plx, card.sep_arcsec, J17, "2MASS J17264054-2237529")]
    for sid in (J05, J19):
        t = meta.loc[meta.source_id == sid].iloc[0]
        result.append(
            estimate(samples[sid][0], t.parallax_other, t.separation_arcsec, sid, t["name"])
        )
    fits = pd.concat(result, ignore_index=True)
    keys = ["source_id", "variant", "kepler"]
    pivot = fits.pivot(index=keys, columns="bound", values="chi2")
    diff = (pivot[True] - pivot[False]).rename("cost_of_bound")
    if diff.min() < -1.0e-6:
        raise ValueError("Failed global profile comparison")
    fits = fits.merge(diff, on=keys, validate="many_to_one")
    fits.to_csv(out / "long_physics.csv", index=False, float_format="%.10g")
