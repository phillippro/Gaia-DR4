"""Local, mass-limited Kepler fits to competing harmonics near 2M1510 B.

Same observations as the periodograms. The nonlinear comparisons are
diagnostics, with no discovery probabilities inferred from local gains.
"""
import numpy as np
import pandas as pd
from scipy.optimize import minimize

from calibrated import corrected
from catalog import table
from download import ROOT
from epochs import EPOCH, design
from family import MODELS
from followup import WIDE
from robust import calibration_terms
from search import Scan, dark_mass, orbit_xy, reflex, wave
from velocities import KM_PER_AU_DAY, contrast, line_of_sight, obs

HALF_WIDTH = 0.75


def rotate(a):
    return np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])


def project(size, c, node, phase):
    return (size * rotate(node) @ np.diag([1.0, c]) @ rotate(phase)).ravel()


def geometry(coeff):
    u, a, vt = np.linalg.svd(np.reshape(coeff, (2, 2)))
    return (
        a[0],
        np.linalg.det(u @ vt) * a[1] / a[0],
        np.arctan2(u[1, 0], u[0, 0]),
        np.arctan2(-vt[0, 1], vt[0, 0]),
    )


def grid_seeds(s, center, host, plx):
    """Find starts with profiled linear coefficients, then enforce the mass bound."""
    e_list = np.array([0.0, 0.25, 0.5, 0.72, 0.87])
    offsets = np.linspace(-HALF_WIDTH, HALF_WIDTH, 23)
    peri = np.arange(18) * 2 * np.pi / 18.0
    e, f, phase = (a.ravel() for a in np.meshgrid(e_list, offsets, peri, indexing="ij"))
    keep = (e > 0) | (phase == 0)
    e, f, phase = e[keep], f[keep], phase[keep]
    p = 1 / (1 / center + f / s.span)
    x, y = orbit_xy(
        s.data.day.to_numpy()[None, :], p[:, None], e[:, None], (phase * p / (2 * np.pi))[:, None]
    )
    u = s.data.u.to_numpy() / s.sigma
    v = s.data.v.to_numpy() / s.sigma
    w = np.stack([x * u, y * u, x * v, y * v], axis=2)
    w = w - s.q @ (s.q.T @ w)
    wt = w.transpose(0, 2, 1)
    q = wt @ s.z
    coeff = np.linalg.solve(wt @ w, q[:, :, None])[:, :, 0]
    max_size = reflex(p, min(13.0, 0.3 * host), host, plx)
    scale = np.minimum(
        1.0, max_size / np.linalg.svd(coeff.reshape(-1, 2, 2), compute_uv=False)[:, 0]
    )
    approx = np.einsum("ij,ij->i", coeff, q) * scale * (2 - scale)
    for ecc in e_list:
        # One start per eccentricity and an extra distinct epoch for e > 0.
        use = e == ecc
        for j in range(1 if ecc == 0 else 2):
            ix = int(np.argmax(np.where(use, approx, -1)))
            size, c, theta, omega = geometry(coeff[ix])
            yield [
                f[ix],
                min(1.0, size / max_size[ix]),
                np.clip(c, -1, 1),
                theta,
                omega,
                e[ix],
                phase[ix],
            ]
            use &= np.cos(phase - phase[ix]) < 0.5


def parameters(z, s, center, host, plx):
    period = 1 / (1 / center + z[0] / s.span)
    axis = z[1] * reflex(period, min(13.0, 0.30 * host), host, plx)
    coeff = project(axis, *z[2:5])
    e, peri = z[5:] if len(z) == 7 else (0.0, 0.0)
    tp = period * (peri % (2 * np.pi)) / (2 * np.pi)
    return period, e, tp, coeff, axis


def likelihood(z, s, center, host, plx):
    """Half the profiled chi-square and its analytic gradient."""
    p, e, tp, c, axis = parameters(z, s, center, host, plx)
    a = c.reshape(2, 2)
    x, y = orbit_xy(s.data.day.to_numpy(), p, e, tp)
    root = np.sqrt(1 - e * e)
    sinE = y / root
    cosE = x + e
    orbit = np.stack([x, y])
    velocity = np.stack([-sinE, root * cosE]) / (1 - e * cosE)
    u = np.stack([s.data.u.to_numpy(), s.data.v.to_numpy()]) / s.sigma
    predict = np.einsum("ij,ij->j", u, a @ orbit)
    r = s.z - s.resid(predict)
    # Projected residual is already orthogonal to the baseline.
    g = -(u * r)
    dot = lambda m: np.sum(g * m)
    cap = reflex(p, min(13.0, 0.3 * host), host, plx)
    rot = rotate(z[3])
    phase = rotate(z[4])
    unit = np.array([[0.0, -1.0], [1.0, 0.0]])
    partial = [
        dot(a @ (velocity * (2 * np.pi * s.t / s.span) - (2 * p / (3 * s.span)) * orbit)),
        dot(cap * rot @ np.diag([1.0, z[2]]) @ phase @ orbit),
        dot(axis * rot @ np.diag([0.0, 1.0]) @ phase @ orbit),
        dot(unit @ a @ orbit),
        dot(a @ unit @ orbit),
    ]
    if len(z) == 7:
        de = velocity * sinE + np.vstack([-np.ones(len(x)), -e * sinE / root])
        partial.extend([dot(a @ de), -dot(a @ velocity)])
    return (r @ r) * 0.5, np.array(partial)


def solve(s, center, host, plx):
    bounds = [
        (-HALF_WIDTH, HALF_WIDTH),
        (0.0, 1.0),
        (-1.0, 1.0),
        (None, None),
        (None, None),
        (0.0, 0.9),
        (None, None),
    ]

    def fit(start):
        return minimize(
            likelihood,
            start,
            args=(s, center, host, plx),
            jac=True,
            method="L-BFGS-B",
            bounds=bounds[: len(start)],
            options={"ftol": 1.0e-12, "maxiter": 500, "maxls": 50},
        )

    results = []
    for start in grid_seeds(s, center, host, plx):
        if start[5] == 0.0:
            circ = fit(start[:5])
            if not circ.success:
                raise ArithmeticError(circ.message)
            start = [*circ.x, 0.05, 0.0]
        trial = fit(start)
        if trial.success:
            results.append(trial)
    if not results:
        raise ArithmeticError("Eccentric optimisation failed")
    ecc = min(results, key=lambda r: r.fun)
    if ecc.fun > circ.fun + 1.0e-5:
        raise ArithmeticError("Circular solution better than all eccentric starts")
    return circ, ecc


def velocity_at(t, p, e, tp, coeff, plx):
    x, y = orbit_xy(t + EPOCH, p, e, tp)
    cosE = x + e
    sinE = y / np.sqrt(1.0 - e * e)
    r = line_of_sight(coeff)
    v = 2 * np.pi * KM_PER_AU_DAY / plx / p
    return v * (-r[0] * sinE + r[1] * cosE * np.sqrt(1.0 - e * e)) / (1.0 - e * cosE)


def compare(root, out, meta, samples):
    t = meta.loc[meta.source_id == WIDE].iloc[0]
    d = samples[WIDE][0]
    raw = table(out, "followup_details").set_index("source_id").loc[WIDE, "day"]
    shifts = table(out, "control_shifts")
    field, _ = corrected(d, shifts[shifts.source_id == WIDE])
    dt, v, err = obs(table(ROOT, "nirspec"), 0, 0)
    rows = []
    for name in MODELS:
        data = field if name.startswith("field") else d
        x = design(data)
        if "instrument" in name:
            x = np.column_stack([x, calibration_terms(data, root)])
        s = Scan(data, x, build=False)
        for mult in [0.5, 1.0, 2.0]:
            center = mult * raw
            for fit in solve(s, center, t.mass_for_sim_mj, t.parallax_mas):
                p, e, tp, coeff, axis = parameters(
                    fit.x, s, center, t.mass_for_sim_mj, t.parallax_mas
                )
                pred = velocity_at(dt, p, e, tp, coeff, t.parallax_mas)
                chi2 = []
                for sign in [-1.0, 1.0]:
                    _, r = contrast(v - sign * pred, err)
                    chi2.append(r @ r)
                gain = s.chi - 2 * fit.fun
                # Remaining gain at the reference frequency after holding the
                # profiled sky+Kepler shape fixed, refitting the baseline.
                rem = data.assign(y=data.y - wave(data, p, e, tp) @ coeff)
                z = Scan(rem, x, build=False).fixed(raw)
                rows.append(
                    dict(
                        source_id=WIDE,
                        variant=name,
                        multiplier=mult,
                        model="circular" if len(fit.x) == 5 else "eccentric",
                        day=p,
                        e=e,
                        tp=tp,
                        alpha_mas=axis,
                        dark_mj=dark_mass(p, axis, t.mass_for_sim_mj, t.parallax_mas),
                        at_cap=fit.x[1] > 0.99999,
                        at_e_limit=e > 0.89999,
                        at_period_edge=abs(fit.x[0]) > HALF_WIDTH - 1.0e-5,
                        gain=gain,
                        additional_82_gain=z["gain"],
                        rv_span_kms=np.ptp(pred),
                        rv_chi2_minus=chi2[0],
                        rv_chi2_plus=chi2[1],
                        cos_e=coeff[0],
                        sin_e=coeff[1],
                        cos_n=coeff[2],
                        sin_n=coeff[3],
                    )
                )
        print("Harmonics", name, flush=True)
    pd.DataFrame(rows).to_csv(out / "harmonics.csv", index=False, float_format="%.10g")
