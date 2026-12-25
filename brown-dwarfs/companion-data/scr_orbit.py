"""Keplerian wide orbit of SCR J1845 with both Gaia sources and relative imaging.

All orbital times use TCB days from J2017.5. Linear motion, distance, colour and
Thiele-Innes constants are profiled at every nonlinear point.
"""
from datetime import date

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.optimize import least_squares

from inventory import read
from orbits import EPOCH, JD, KM, MJ, YR, xy
from scr_input import A, B

MAS = 180.0 * 3600.0 * 1000.0 / np.pi
TREF = 2017.5
OLD = (70.0, 0.4, 1996.0, 0.8)
SEEDS = [
    OLD,
    (36.4, 0.78, 2000.3, 0.53),
    (42.0, 0.5, 1998.0, 0.5),
    (51.0, 0.24, 1993.0, 0.53),
    (85.0, 0.9, 2001.0, 0.53),
    (115.0, 0.55, 1998.0, 0.53),
    (160.0, 0.25, 2000.0, 0.85),
    (22.0, 0.28, 1998.0, 0.6),
    (62.0, 0.44, 2004.0, 0.55),
    (45.0, 0.8, 1980.0, 0.8),
    (110.0, 0.15, 1985.0, 0.7),
]


def frame(ra, dec):
    a, d = np.deg2rad([ra, dec])
    return np.array(
        [
            [-np.sin(a), np.cos(a), 0.0],
            [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)],
            [np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)],
        ]
    )


def records(path="results/scr_epochs.csv"):
    data = []
    for r in read("input/scr_relative.csv"):
        d = (date.fromisoformat(r["date"]) - date(2010, 1, 1)).days + 0.5 - EPOCH
        rho = float(r["sep_mas"])
        data.append(
            dict(
                date=r["date"],
                t=d,
                mode="published",
                rho=rho,
                pa=float(r["pa_deg"]),
                sr=np.hypot(2.0, float(r["sigma_sep"])),
                st=np.hypot(2.0, rho * np.deg2rad(float(r["sigma_pa"]))),
                rs=0.0,
                rt=0.0,
            )
        )
    q = [r for r in read(path) if r["adopt"] == "True"]
    time = Time([float(r["mjd"]) for r in q], scale="utc", format="mjd")
    los = frame(281.30049, -63.96032)[2]
    t = (time.tcb.jd - JD) + los @ get_body_barycentric("earth", time).xyz.to_value(
        "au"
    ) * 499.00478 / 86400.0
    for r, k in zip(q, t):
        rho = float(r["sep"])
        mode = "ERIS" if r["instrument"] == "ERIS" else "NACO"
        data.append(
            dict(
                date=r["date"],
                t=k,
                mode=mode,
                rho=rho,
                pa=float(r["pa"]),
                sr=float(r["independent_radial_mas"]),
                st=float(r["independent_transverse_mas"]),
                rs=rho * float(r["global_scale"]),
                rt=rho * np.deg2rad(float(r["global_north_deg"])),
            )
        )
    return data


class Pair:
    def __init__(
        self,
        rows,
        *,
        full=False,
        rv=-18.2,
        jitter=2.5,
        refit=False,
        fixed_q=None,
        exclude="",
        old=False,
        omit_b=False,
        independent=False,
        plate="header",
        floor=1.0,
        no_eris=False,
        skip=(),
        errors=None
    ):
        visits = pd.read_csv("input/scr_visits.csv", dtype={"source_id": str, "transit_id": str})
        if not full:
            visits = visits[~visits.multi]
        v = visits.sort_values("day").reset_index(drop=True)
        from_a = v.source_id == A
        origin = frame(*v.loc[from_a, ["ra0", "dec0"]].iloc[0])
        local = frame(*v.loc[~from_a, ["ra0", "dec0"]].iloc[0])
        axes = v.loc[~from_a, ["u", "v"]].values @ local[:2] @ origin.T
        v.loc[~from_a, ["u", "v"]] = axes[:, :2]
        v.loc[~from_a, "y"] -= axes[:, 2] * MAS
        if omit_b:
            v = v.loc[from_a].reset_index(drop=True)
        if exclude:
            v = v.loc[v.transit_id != exclude].reset_index(drop=True)
        if skip:
            v = v.loc[~v.transit_id.isin(skip)].reset_index(drop=True)
        if errors:
            v["sigma"] = np.array([errors.get(i, s) for i, s in zip(v.transit_id, v.sigma)])
        self.g = v
        self.q = fixed_q
        self.ng = len(v)
        m = v.source_id.values == B
        self.b = m
        self.im = []
        for raw in rows:
            r = raw.copy()
            if (
                r["date"] == exclude
                or (old and r["mode"] != "published")
                or (no_eris and r["mode"] == "ERIS")
            ):
                continue
            if r["mode"] == "NACO" and plate in ("minus", "plus"):
                r["rho"] *= 13.22 / 13.27
                r["pa"] += -0.55 if plate == "minus" else 0.55
            self.im.append(r)
        n = len(self.im)
        self.n = n
        col = lambda k: np.array([r[k] for r in self.im])
        sr = col("sr")
        st = col("st")
        a = np.deg2rad(col("pa"))
        self.t = np.r_[v.day - EPOCH, col("t"), col("t")]
        self.u = np.r_[v.u, np.sin(a), np.cos(a)]
        self.v = np.r_[v.v, np.cos(a), -np.sin(a)]
        self.data = np.r_[v.y, col("rho"), np.zeros(n)]
        self.sig = np.hypot(v.sigma.values, jitter * m)
        cov = np.diag(np.r_[sr, st] ** 2)
        for mode in ("NACO", "ERIS"):
            mask = col("mode") == mode
            for w in (np.r_[col("rs") * mask, np.zeros(n)], np.r_[np.zeros(n), col("rt") * mask]):
                cov += np.diag(w ** 2) if independent else np.outer(w, w)
        self.cov = cov * floor ** 2
        self.W = np.linalg.inv(np.linalg.cholesky(self.cov))
        self.y = self.white(self.data)
        dt = self.t / YR
        self.scale = 1.0 - rv * YR / KM * 0.250 / 206264.806 * dt
        t = dt[: self.ng] * self.scale[: self.ng]
        base = np.column_stack(
            [
                v.u,
                v.v,
                v.u * t,
                v.v * t,
                v.pf * self.scale[: self.ng],
                v.colour * (~m),
                v.colour * m,
            ]
        )
        if omit_b:
            base = base[:, :6]
        if refit:
            base = np.column_stack([base, m * v.u, m * v.v, m * v.u * t, m * v.v * t])
        self.base = np.pad(base, [(0, 2 * n), (0, 0)])
        self.coldim = base.shape[1]
        self.wbase = self.white(self.base)
        self.nlin = base.shape[1] + 4
        self.host = np.r_[m, np.ones(2 * n)]
        self.angles = np.stack([self.u, self.v], axis=1)

    def white(self, z):
        return np.concatenate(
            [z[: self.ng] / self.sig.reshape((-1,) + (1,) * (z.ndim - 1)), self.W @ z[self.ng :]],
            axis=0,
        )

    def shape(self, theta):
        P, e, tp, q = theta
        x, y = xy(self.t, P * YR, e, (TREF - tp) / P)
        k = self.scale.copy()
        k[: self.ng] *= self.b - q / (1.0 + q)
        return k[:, None] * np.column_stack([self.u * x, self.u * y, self.v * x, self.v * y])

    def basis(self, theta):
        return np.column_stack([self.wbase, self.white(self.shape(theta))])

    def fit(self, start=OLD, offset=None, extra=None, locked=None):
        fixed = self.q
        active = [0, 1, 2, 3] if fixed is None else [0, 1, 2]
        init = np.array(start, dtype=float).copy()
        if fixed is not None:
            init[3] = fixed
        if locked:
            for i, x in locked.items():
                init[i] = x
                if i in active:
                    active.remove(i)
        y = self.y if offset is None else self.y - self.white(offset)

        def profile(h, collect=False):
            theta = init.copy()
            theta[active] = h
            X = self.basis(theta)
            if extra is not None:
                X = np.column_stack([X, self.white(extra)])
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            z = y - X @ beta
            if not collect:
                return z
            coef = beta[self.coldim : self.nlin]
            result = dict(
                theta=theta, coef=coef, beta=beta, z=z, chi=z @ z, dof=len(z) - len(beta) - len(h)
            )
            return result

        bounds = np.array([[12.0, 0.001, 1970.0, 0.015], [180.0, 0.96, 2040.0, 2.0]])
        fit = least_squares(
            profile,
            init[active],
            bounds=bounds[:, active],
            x_scale=np.array([20.0, 0.25, 4.0, 0.35])[active],
            ftol=2.0e-10,
            xtol=1.0e-10,
            gtol=1.0e-8,
            max_nfev=420,
        )
        res = profile(fit.x, True)
        res.update(ok=bool(fit.success), nfev=fit.nfev)
        return res

    def best(self, seeds=SEEDS, **kw):
        answers = [self.fit(s, **kw) for s in seeds]
        if not any(r["ok"] for r in answers):
            raise RuntimeError("No converged binary fit")
        return min((r for r in answers if r["ok"]), key=lambda r: r["chi"]), answers

    def describe(self, fit):
        p, e, tp, q = fit["theta"]
        plx = fit["beta"][4]
        c = fit["coef"].reshape(2, 2)
        a, b = np.linalg.svd(c, compute_uv=False)
        inc = np.rad2deg(np.arccos(b / a))
        mass = (a / plx) ** 3 * MJ / p ** 2
        d = self.data - (
            self.base @ fit["beta"][: self.coldim] + self.shape(fit["theta"]) @ fit["coef"]
        )
        vg = d[: self.ng]
        im = d[self.ng :].reshape(2, -1)
        return dict(
            n_a=(~self.b).sum(),
            n_b=self.b.sum(),
            images=self.n,
            chi2=fit["chi"],
            dof=fit["dof"],
            period_yr=p,
            ecc=e,
            tp=tp,
            q=q,
            plx=plx,
            axis_mas=a,
            inclination_folded_deg=inc,
            mass_A_mj=mass / (1.0 + q),
            mass_B_mj=mass * q / (1.0 + q),
            rms_A=np.mean(vg[~self.b] ** 2) ** 0.5,
            rms_B=np.mean(vg[self.b] ** 2) ** 0.5 if self.b.sum() else "",
            rms_image=np.mean(im ** 2) ** 0.5,
            max_image=np.linalg.norm(im, axis=0).max(),
            **dict(zip("AFBG", fit["coef"])),
            success=fit["ok"]
        )

    def tangent(self, fit):
        c = fit["coef"]
        h = fit["theta"]
        cols = [self.basis(h)]
        for j, step in enumerate([1.0e-5, 1.0e-7, 1.0e-5, 1.0e-7]):
            if j == 3 and self.q is not None:
                continue
            v = np.eye(4)[j] * step
            g = self.white((self.shape(h + v) - self.shape(h - v)) @ c) / (2 * step)
            cols.append(g)
        D = np.column_stack(cols)
        assert np.linalg.matrix_rank(D) == D.shape[1]
        return np.linalg.qr(D)[0]

    def fixed(self, p, e, ph, c):
        x, y = xy(self.t, p, e, ph)
        published = np.r_[
            np.zeros(self.ng, bool), np.tile([r["mode"] == "published" for r in self.im], 2)
        ]
        if np.any(published):
            dh, ww = np.polynomial.legendre.leggauss(8)
            a, b = xy(self.t[published, None] + dh[None, :] * 0.5, p, e, ph)
            x[published] = a @ (ww * 0.5)
            y[published] = b @ (ww * 0.5)
        return self.host * (np.column_stack([self.u * x, self.u * y, self.v * x, self.v * y]) @ c)


def forward(t, r):
    P = r["period_yr"]
    x, y = xy(t, P * YR, r["ecc"], (TREF - r["tp"]) / P)
    return np.column_stack([x, y]) @ np.array([r[k] for k in "AFBG"]).reshape(2, 2).T


def base_test():
    old_rows = [
        dict(
            date=r["date"],
            t=(date.fromisoformat(r["date"]) - date(2010, 1, 1)).days + 0.5 - EPOCH,
            mode="published",
            rho=float(r["sep_mas"]),
            pa=float(r["pa_deg"]),
            sr=np.hypot(2.0, float(r["sigma_sep"])),
            st=np.hypot(2.0, float(r["sep_mas"]) * np.deg2rad(float(r["sigma_pa"]))),
            rs=0.0,
            rt=0.0,
        )
        for r in read("input/scr_relative.csv")
    ]
    m = Pair(old_rows)
    res = m.fit(OLD)
    desc = m.describe(res)
    print(desc)
    q = read("input/scr_prior_models.csv")[0]
    for a, k in [("chi2", "chi2"), ("mass_B_mj", "mass_B_mj"), ("period_yr", "period_year")]:
        assert abs(float(q[k]) - desc[a]) < 0.02, (a, q[k], desc[a])
    print("Reproduced four original visits")
    return desc


if __name__ == "__main__":
    base_test()
