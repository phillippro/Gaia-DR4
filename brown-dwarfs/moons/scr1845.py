"""Independent short-arc check for SCR J1845-6357 B with resolved imaging.

The relative measurements are Table 1 of Vigan et al. 2012, including the
earlier Montagnier, Biller and Kasper measurements. Dates use noon as midpoint.
"""
from datetime import date

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from catalog import table
from epochs import EPOCH, YEAR, blocks, design, read_file
from search import JUP, angular, dark_mass, orbit_xy, reflex, score, tail, wave
from survey import NOISE, SEED

A = "6439125097427143808"
B = "6439125097428575360"
# date, rho, sigma_rho [mas], PA and sigma_PA [degrees east of north]
IMAGES = [
    ("2005-05-01", 1176.0, 1.0, 170.22, 0.08),
    ("2005-05-28", 1170.0, 3.0, 170.20, 0.13),
    ("2006-05-02", 1064.0, 4.0, 177.20, 0.06),
    ("2010-10-20", 817.0, 3.0, 227.92, 0.46),
]
MAS = 180 * 3600 * 1000 / np.pi


def frame(ra, dec):
    a, d = np.deg2rad([ra, dec])
    return np.array(
        [
            [-np.sin(a), np.cos(a), 0],
            [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)],
            [np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)],
        ]
    )


class Resolved:
    def __init__(self, visits, single=True, floor_im=2.0, rv=-18.2, drop=None, jit_b=1.0):
        v = visits.loc[~visits.multi if single else visits.multi.notna()].copy()
        v = v.sort_values("day").reset_index(drop=True)
        if drop:
            v = v.loc[~v.transit_id.isin(drop)].reset_index(drop=True)
        self.visits = v
        self.which = (v.source_id == B).to_numpy()
        origin = frame(*v.loc[~self.which, ["ra0", "dec0"]].iloc[0])
        local = frame(*v.loc[self.which, ["ra0", "dec0"]].iloc[0])
        axes = v.loc[self.which, ["u", "v"]].to_numpy() @ local[:2] @ origin.T
        v.loc[self.which, ["u", "v"]] = axes[:, :2]
        v.loc[self.which, "y"] -= MAS * axes[:, 2]
        self.ng = len(v)
        eps = np.hypot(v.sigma, self.which * jit_b)
        im = pd.DataFrame(IMAGES, columns=["date", "rho", "err", "pa", "angerr"])
        times = [(date.fromisoformat(s) - date(2010, 1, 1)).days for s in im.date]
        # J2010.0 is JD 2455197.5 (2010-01-01 00:00). Assume noon.
        day = np.asarray(times) + 0.5
        ang = np.deg2rad(im.pa)
        self.day = np.r_[v.day, day, day]
        self.y = np.r_[v.y, im.rho, np.zeros(len(im))]
        self.u = np.r_[v.u, np.sin(ang), np.cos(ang)]
        self.v = np.r_[v.v, np.cos(ang), -np.sin(ang)]
        self.sigma = np.r_[
            eps, np.hypot(im.err, floor_im), np.hypot(im.rho * np.deg2rad(im.angerr), floor_im)
        ]
        # Leading perspective term at 4 pc. RV proxy from Gaia DR4 nearest-star
        # paper, Table A.4. Compare with the zero-rate fit.
        t = (self.day - EPOCH) / YEAR
        self.scale = 1 - rv * (86400 * YEAR / 149597870.7) * 0.250 / 206264.806 * t
        ts = t[: self.ng] * self.scale[: self.ng]
        self.base = np.zeros((len(t), 7))
        self.base[: self.ng] = np.column_stack(
            [
                v.u,
                v.v,
                ts * v.u,
                ts * v.v,
                v.pf * self.scale[: self.ng],
                v.colour * (~self.which),
                v.colour * self.which,
            ]
        )

    def matrix(self, theta):
        period, ecc, tp, q = theta
        x, z = orbit_xy(self.day, period * YEAR, ecc, (tp - 2017.5) * YEAR)
        k = self.scale.copy()
        k[: self.ng] *= self.which - q / (1 + q)
        return np.column_stack(
            [self.base, self.u * x * k, self.u * z * k, self.v * x * k, self.v * z * k]
        )

    def fit(self, start=(70.0, 0.4, 1996.0, 0.8), extra=None, q_fixed=None):
        def linear(theta, all_terms=False):
            if q_fixed is not None:
                theta = np.r_[theta[:3], q_fixed]
            m = self.matrix(theta)
            if extra is not None:
                m = np.column_stack([m, extra])
            x = m / self.sigma[:, None]
            y = self.y / self.sigma
            beta = np.linalg.lstsq(x, y, rcond=None)[0]
            residual = y - x @ beta
            return (residual, np.r_[theta, beta]) if all_terms else residual

        n = 4 if q_fixed is None else 3
        fit = least_squares(
            linear,
            start[:n],
            bounds=([12.0, 0.001, 1980.0, 0.015][:n], [180.0, 0.97, 2050.0, 2.0][:n]),
            x_scale=[10.0, 0.2, 3.0, 0.2][:n],
            ftol=1e-11,
            xtol=1e-11,
            max_nfev=800,
        )
        if not fit.success:
            raise RuntimeError("Joint fit failed")
        return linear(fit.x, True)

    def summary(self, p, z):
        a = np.linalg.svd(p[11:15].reshape(2, 2), compute_uv=False)[0]
        total = (a / p[8]) ** 3 * JUP / p[0] ** 2
        r = (z * self.sigma)[: self.ng]
        mask = self.which
        return dict(
            n_a=int((~mask).sum()),
            n_b=int(mask.sum()),
            chi2=z @ z,
            dof=len(z) - len(p),
            period_year=p[0],
            ecc=p[1],
            tp_year=p[2],
            q=p[3],
            plx=p[8],
            a_mas=a,
            mass_A_mj=total / (1 + p[3]),
            mass_B_mj=total * p[3] / (1 + p[3]),
            rms_A=np.sqrt(np.mean(r[~mask] ** 2)),
            rms_B=np.sqrt(np.mean(r[mask] ** 2)),
            max_B_abs=np.max(np.abs(r[mask])),
            max_image_sigma=np.max(abs(z[self.ng :])),
        )

    def wave(self, freq, images=True):
        # Relative astrometry measures B - A. B contributes with positive sign.
        k = np.r_[
            self.which.astype(float),
            np.full(len(self.day) - self.ng, np.sinc(freq) if images else 0.0),
        ]
        phase = (self.day - EPOCH) * 2 * np.pi * freq
        x, y = np.cos(phase) * k, np.sin(phase) * k
        return np.column_stack([self.u * x, self.u * y, self.v * x, self.v * y])

    def tangent(self, p, fixed=False, extra=None):
        columns = []
        for k, step in enumerate([1e-4, 1e-6, 1e-5, 1e-6][: (3 if fixed else 4)]):
            delta = np.zeros(4)
            delta[k] = step
            columns.append(
                (self.matrix(p[:4] + delta) - self.matrix(p[:4] - delta)) @ p[4:15] / (2 * step)
            )
        columns.append(self.matrix(p[:4]))
        if extra is not None:
            columns.append(extra)
        w = np.column_stack(columns) / self.sigma[:, None]
        if np.linalg.matrix_rank(w) != w.shape[1]:
            raise ValueError("Check binary tangent matrix")
        return np.linalg.qr(w)[0]


def secondary_terms(m):
    """Allow Gaia-only offsets and linear drifts on B in a stress test."""
    t = (m.day - EPOCH) / YEAR
    w = np.r_[m.which, np.zeros(len(m.day) - m.ng)]
    return w[:, None] * np.column_stack([m.u, m.v, m.u * t, m.v * t])


def joint_peaks(day, u, v, sigma, use, imaging, basis, z, mass, plx, draws, tag):
    """Host-only perturbations after projecting out the common binary fit.

    Compress the residuals onto the span of projected B and imaging rows.
    Test and simulate in that span, so the many primary-only residual modes
    do not set the noise scale for the much fainter secondary.
    """
    proj = np.eye(len(day))[:, use] - basis @ basis[use].T
    left, diag, right = np.linalg.svd(proj, full_matrices=False)
    keep = diag > 1.0e-8
    left, rot = left[:, keep], diag[keep, None] * right[keep, :]
    np.testing.assert_allclose(left @ rot, proj, rtol=1e-7, atol=1e-8)
    y = left.T @ z
    chi = y @ y
    n = len(y)
    span = np.ptp(day[use])
    freq = np.linspace(1 / 300, 1.0, int(np.ceil(5 * span * (1 - 1 / 300))) + 1)
    bank = np.empty((len(freq), 4, n), np.float32)
    gain = np.empty(len(freq))
    coeff = np.empty((len(freq), 4))
    for i in range(0, len(freq), 384):
        sl = slice(i, i + 384)
        f = freq[sl, None]
        phase = f * (day[use] - EPOCH) * 2 * np.pi
        fac = np.where(imaging[use], np.sinc(f), 1.0) / sigma[use]
        x, a = np.cos(phase) * fac, np.sin(phase) * fac
        w = np.stack([x * u[use], a * u[use], x * v[use], a * v[use]], axis=2)
        q, r = np.linalg.qr(rot @ w)
        if np.max(np.linalg.cond(r)) > 1.0e7:
            raise ValueError("Singular joint trial")
        qt = q.transpose(0, 2, 1)
        bank[sl] = qt
        t = qt @ y
        gain[sl] = (t * t).sum(axis=1)
        coeff[sl] = np.linalg.solve(r, t[:, :, None])[:, :, 0]
    j = int(gain.argmax())
    alpha = angular(coeff[j])[0]
    p = 1 / freq[j]
    val = score(gain[j] / chi, n)
    result = dict(
        day=p,
        alpha_mas=alpha,
        conditional_mj=dark_mass(p, alpha, mass, plx),
        max13_mas=reflex(p, 13.0, mass, plx),
        n_grid=len(freq),
        projected_df=n,
        linear_gain=gain[j],
        grid_score=val,
        draws=draws,
    )
    h = np.sum(basis * basis, axis=1)
    if h.max() >= 1 - 1.0e-8:
        raise ValueError("Degenerate leverage")
    jtime = np.argsort(day)
    labels = blocks(day[jtime])[np.argsort(jtime)]
    rng = np.random.default_rng([SEED, tag])
    for kind in NOISE:
        if kind == "wild":
            sign = rng.choice([-1.0, 1.0], (draws, int(labels.max()) + 1)).T
            raw = (z / np.sqrt(1 - h))[:, None] * sign[labels]
            draws_y = left.T @ raw
        else:
            draws_y = rng.normal(size=(n, draws))
        maxval = []
        b = bank.reshape(-1, n)
        for i in range(0, draws, 96):
            x = draws_y[:, i : i + 96]
            r = (b @ np.ascontiguousarray(x, np.float32)).reshape(len(freq), 4, -1)
            power = np.einsum("ijk,ijk->ik", r, r).max(axis=0)
            maxval.append(score(power / (x * x).sum(axis=0), n))
        result[kind + "_fap"] = tail(np.concatenate(maxval), val)
    return result


def scr0838(root, draws):
    """Second dynamical pair. Use Gaia's P, e, T and q, solve the linear terms."""
    a, b = "5302788969816553600", "5302788969816553472"
    o = table(root, "orbits").set_index("source_id").loc[a]
    d = read_file(root / "epoch_orbit.csv")[0].sort_values("day").reset_index(drop=True)
    use = (d.source_id == b).to_numpy()
    f1 = frame(*d.loc[~use, ["ra0", "dec0"]].iloc[0])
    f2 = frame(*d.loc[use, ["ra0", "dec0"]].iloc[0])
    axes = d.loc[use, ["u", "v"]].to_numpy() @ f2[:2] @ f1.T
    d.loc[use, ["u", "v"]] = axes[:, :2]
    d.loc[use, "y"] -= MAS * axes[:, 2]
    sig = np.hypot(
        d.sigma.to_numpy(),
        np.where(use, o.astrometric_jitter_secondary, o.astrometric_jitter_primary),
    )
    sky = design(d, 1, colour=False)
    k = use - o.mass_ratio / (1 + o.mass_ratio)
    w = wave(d, o.period, o.eccentricity, o.t_periastron) * k[:, None]
    base = np.column_stack([sky, (~use) * d.colour, use * d.colour, w])
    th = 3 * np.arctan2(d.u, d.v)
    extra = np.column_stack([use * np.cos(th), use * np.sin(th)])
    rows, trials = [], []
    for name, m in [
        ("catalog dynamics", base),
        ("plus B harmonic", np.column_stack([base, extra])),
    ]:
        x, y = m / sig[:, None], d.y.to_numpy() / sig
        beta = np.linalg.lstsq(x, y, rcond=None)[0]
        z = y - x @ beta
        r = z * sig
        row = dict(
            name="SCR 0838-5855 B",
            variant=name,
            n_a=(~use).sum(),
            n_b=use.sum(),
            n_multi_b=d.multi[use].sum(),
            chi2=z @ z,
            dof=len(z) - len(beta),
            period_year=o.period / YEAR,
            ecc=o.eccentricity,
            tp_year=2017.5 + o.t_periastron / YEAR,
            q=o.mass_ratio,
            q_fixed=True,
            plx=beta[4],
            a_mas=angular(beta[7:11])[0],
            mass_A_mj=o.mass_primary * JUP,
            mass_B_mj=o.mass_secondary * JUP,
            rms_A=np.mean(r[~use] ** 2) ** 0.5,
            rms_B=np.mean(r[use] ** 2) ** 0.5,
            max_B_abs=abs(r[use]).max(),
        )
        rows.append(row)
        peak = joint_peaks(
            d.day.to_numpy(),
            d.u.to_numpy(),
            d.v.to_numpy(),
            sig,
            use,
            np.zeros(len(use), bool),
            np.linalg.qr(x)[0],
            z,
            o.mass_secondary * JUP,
            o.parallax,
            draws,
            83,
        )
        trials.append(dict(name=row["name"], variant=name, **peak))
        print("Joint", row["name"], name, peak["day"], peak["wild_fap"], flush=True)
    return rows, trials


def joint(root, out, draws=4999):
    rows, trials = [], []
    d = read_file(root / "epoch_scrpair.csv")[0]
    # 2.5 mas is an additional scatter scale for the secondary. The
    # sensitivity cases are diagnostics, not separate discovery tests.
    cases = [
        ("nominal", {}),
        ("zero radial velocity", dict(rv=0.0)),
        ("all unblended", dict(single=False)),
        ("image floor 5 mas", dict(floor_im=5.0)),
        ("drop largest B residual", dict(drop=["60760371612357243"])),
        ("fixed q plus B drift", {}),
    ]
    for name, opts in cases:
        m = Resolved(d, jit_b=2.5, **opts)
        fixed = name == "fixed q plus B drift"
        aux = secondary_terms(m) if fixed else None
        q = 0.53 if fixed else None
        z, p = m.fit(extra=aux, q_fixed=q)
        row = dict(
            name="SCR J1845-6357 B",
            variant=name,
            q_fixed=fixed,
            n_multi_b=m.visits.multi[m.which].sum(),
            **m.summary(p, z)
        )
        if fixed:
            row["dof"] += 1
            row.update(B_offset_E=p[15], B_offset_N=p[16], B_drift_E=p[17], B_drift_N=p[18])
        rows.append(row)
        if name not in ("nominal", "fixed q plus B drift"):
            continue
        images = np.arange(len(m.day)) >= m.ng
        sel = np.r_[m.which, np.ones(len(m.day) - m.ng, bool)]
        basis = m.tangent(p, fixed=fixed, extra=aux)
        peak = joint_peaks(m.day, m.u, m.v, m.sigma, sel, images, basis, z, 45.0, p[8], draws, 1845)
        w = m.wave(1 / peak["day"])
        if fixed:
            w = np.column_stack([aux, w])
        rz, rp = m.fit(p, extra=w, q_fixed=q)
        peak.update(
            nonlinear_gain=z @ z - rz @ rz,
            nonlinear_alpha_mas=angular(rp[-4:])[0],
            nonlinear_period_year=rp[0],
            nonlinear_q=rp[3],
        )
        trials.append(dict(name=row["name"], variant=name, **peak))
        print("Joint", row["name"], name, peak["day"], peak["wild_fap"], flush=True)
    other, scans = scr0838(root, draws)
    pd.DataFrame(rows + other).to_csv(out / "scr_models.csv", index=False, float_format="%.10g")
    pd.DataFrame(trials + scans).to_csv(out / "scr_search.csv", index=False, float_format="%.10g")
