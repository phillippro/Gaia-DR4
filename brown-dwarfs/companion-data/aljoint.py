"""Dynamic tests on AL 189 B using both Gaia time series and VISTA epochs."""

from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar

from inventory import FOCUS, read, save
from orbits import EPOCH, MJ, YR, calc_mass, projected, scans, xy
from queries import catalog
from vframes import parallax

S = FOCUS[5]
G = catalog()
B = G[S]
A = G[B["links"]]
PLX = float(A["parallax"])
MASS = 0.07 * MJ
SPEED = float(A["radial_velocity"])


@lru_cache(None)
def gaia(src):
    r = G[src]
    d = scans(src)
    t = d.day.to_numpy() - EPOCH
    col = lambda k: d[k].to_numpy()
    u, v, pf = map(col, ["u", "v", "pf"])
    sky = col("y") - PLX * pf - (u * float(r["pmra"]) + v * float(r["pmdec"])) * t / YR
    return dict(t=t, u=u, v=v, pf=pf, y=sky, sig=col("sigma"), colour=col("colour"))


def positions(kind="vista", profile="moffat", bands="Ks", law="field", calib="affine", omit=None):
    rows = read("results/" + kind + "_plates.csv")
    by = defaultdict(list)
    for a in rows:
        if (
            a["source_id"] != S
            or a["profile"] != profile
            or a["role"] != "target"
            or a["admit"] != "1"
            or a["band"] not in bands.split()
        ):
            continue
        t = int(float(a["mjd"]))
        if t == omit or (omit == "last" and t > 58000):
            continue
        ex = max(5.0, 145.0 * float(a["fwhm_px"]) / float(a["contrast"]))
        x, y = ("east", "north") if calib == "affine" else ("shift_e", "shift_n")
        by[t, a["band"]].append(
            [
                float(a["mjd"]),
                float(a[x]),
                float(a[y]),
                np.hypot(float(a["scatter_e"]), ex),
                np.hypot(float(a["scatter_n"]), ex),
            ]
        )
    out = []
    for (t, filt), a in sorted(by.items()):
        tm, x, y, ex, ey = np.median(a, axis=0)
        scatter = np.std(a, axis=0)[1:3]
        if law == "field":
            err = np.array([ex, ey])
        elif law == "constant":
            err = np.full(2, 5.0)
        elif law == "calibrated":
            err = np.maximum(3.0, np.array([ex, ey]) * 0.50)
        else:
            raise ValueError(law)
        # Do not shrink the common error by the number of overlapping pawprints.
        err = np.maximum(err, scatter)
        out.append(
            dict(night=t, band=filt, mjd=tm, east=x, north=y, se=err[0], sn=err[1], n=len(a))
        )
    return out


def ir(z):
    col = lambda k: np.array([r[k] for r in z])
    t, pf1, pf2 = parallax(col("mjd"), float(B["ra"]), float(B["dec"]))
    u = np.ones(len(t))
    v = np.zeros(len(t))
    pf = np.r_[pf1, pf2]
    return dict(
        t=np.tile(t, 2),
        u=np.r_[u, v],
        v=np.r_[v, u],
        pf=pf,
        sig=np.r_[col("se"), col("sn")],
        y=np.r_[col("east"), col("north")] - (PLX - float(B["parallax"])) * pf,
        band=np.tile(col("band"), 2),
    )


def blocks(t, gap):
    order = np.argsort(t)
    b = np.cumsum(np.r_[True, np.diff(t[order]) > gap])
    return b[np.argsort(order)]


class Fit:
    """A fixed-covariance fit with arbitrary reference-frame zero points."""

    def __init__(
        self,
        sample="both",
        kind="vista",
        profile="moffat",
        bands="Ks",
        err="field",
        calib="affine",
        omit=None,
        gaia_err="catalog",
        rho=0.0,
        nuisance="linear",
        pm="common",
        drop=None,
        plx="common",
        side="B",
    ):
        parts = {}
        self.options = dict(
            sample=sample,
            images=kind,
            profile=profile,
            bands=bands,
            error=err,
            calib=calib,
            omit=omit,
            gaia_err=gaia_err,
            rho=rho,
            nuisance=nuisance,
            pm=pm,
            plx=plx,
            side=side,
        )
        if sample in ("both", "sky", "B"):
            parts["B"] = gaia(S)
        if sample in ("both", "sky", "A") and plx != "free":
            parts["A"] = gaia(B["links"])
        if sample in ("both", "ir", "B+ir"):
            if sample == "B+ir":
                parts["B"] = gaia(S)
            self.z = positions(kind, profile, bands, err, calib, omit)
            if not self.z:
                raise ValueError("No infrared data")
            parts["IR"] = ir(self.z)
        concat = lambda k: np.concatenate([a[k] for a in parts.values()])
        self.part = np.concatenate([np.full(len(a["t"]), name) for name, a in parts.items()])
        self.t, self.u, self.v, self.pf, self.y, self.s = map(
            concat, ("t", "u", "v", "pf", "y", "sig")
        )
        n = len(self.t)
        T = self.t / YR
        mu = np.zeros(n)
        for k in parts:
            m = self.part == k
            cat = A if k == "A" else B
            mu[m] = self.u[m] * float(cat["pmra"]) + self.v[m] * float(cat["pmdec"])
        # Perspective acceleration at the primary's velocity.
        self.y += mu * T ** 2 * SPEED / 4.74047 * PLX / 206264806.0
        cols = {}

        def on(k, x):
            out = np.zeros(n)
            out[self.part == k] = x
            return out

        if plx != "fixed":
            cols["parallax"] = self.pf
        for k, src in parts.items():
            m = self.part == k
            if k == "IR":
                for band in sorted(set(src["band"])):
                    sel = on(k, (src["band"] == band).astype(float))
                    for tag, uv in [("e", self.u), ("n", self.v)]:
                        cols[k + "_" + band + "_" + tag] = sel * uv
            else:
                cols[k + "_e"] = self.u * m
                cols[k + "_n"] = self.v * m
                cols[k + "_colour"] = on(k, src["colour"])
                if nuisance == "scan" and k == "B":
                    theta = np.arctan2(self.u, self.v)
                    cols["cos3"] = np.cos(3 * theta) * m
                    cols["sin3"] = np.sin(3 * theta) * m
                if nuisance == "quadratic":
                    cols[k + "_acc_e"] = self.u * m * T * T
                    cols[k + "_acc_n"] = self.v * m * T * T
            prefix = "B" if k == "IR" and pm == "common" else k
            for tag, uv in [("e", self.u), ("n", self.v)]:
                key = prefix + "_pm_" + tag
                cols[key] = cols.get(key, 0) + m * uv * T
        X = np.stack(list(cols.values()), axis=1)
        self.columns = list(cols)
        # Group closely spaced scans within instrument. Each ground position
        # contributes two coordinates to the same group.
        self.g = np.zeros(n, int)
        for name in parts:
            loc = self.part == name
            self.g[loc] = self.g.max() + blocks(self.t[loc], 7.0)
        self.g -= 1
        if drop is not None:
            keep = self.g != drop
            for k in ("u", "v", "t", "pf", "s", "part", "y", "g"):
                setattr(self, k, getattr(self, k)[keep])
            X = X[keep]
            self.g = np.unique(self.g, return_inverse=True)[1]
        m = self.part == "B"
        # This scaling counts even coherent sky residuals as nuisance scatter.
        if gaia_err == "null" and m.any():
            self.s[m] *= np.sqrt(157.86526019 / 44.0)
        if gaia_err == "orbit" and m.any():
            self.s[m] *= 1.12
        if gaia_err == "extra" and m.any():
            self.s[m] = np.hypot(self.s[m], 2.0)
        cov = np.eye(len(self.s))
        if rho > 0:
            thick = self.part != "IR"
            cov += rho * (
                (self.g[:, None] == self.g)
                & thick[:, None]
                & thick[None, :]
                & (~np.eye(len(thick), dtype=bool))
            )
        self.chol = np.linalg.cholesky(cov) * self.s[:, None]
        self.L = solve_triangular(self.chol, np.eye(len(X)), lower=True)
        self.X = X
        assert np.linalg.matrix_rank(self.L @ X) == X.shape[1]
        self.Q = np.linalg.qr(self.L @ X)[0]
        self.R = self.L - self.Q @ (self.Q.T @ self.L)
        self.r = self.R @ self.y
        self.chi = self.r @ self.r
        self.df = len(self.r) - X.shape[1]
        use = (self.part == side) | (self.part == "IR")
        if side == "A":
            use = self.part == "A"
        self.east = self.u * use
        self.north = self.v * use

    def basis(self, p, e=0.0, phase=0.0):
        x, y = xy(self.t, p, e, phase)
        return np.stack([x * self.east, y * self.east, x * self.north, y * self.north], axis=-1)

    def grid(self, periods, e=0.0, phase=0.0):
        periods = np.array(periods)
        Z = self.R @ self.basis(periods[:, None], e, phase)
        lin = Z.transpose(0, 2, 1) @ self.r
        H = Z.transpose(0, 2, 1) @ Z
        coeff = np.linalg.solve(H, lin[:, :, None])[:, :, 0]
        return np.sum(coeff * lin, axis=1), coeff

    def fit(self, p, e=0.0, phase=0.0, coeff=None, cap=None):
        X = self.basis(p, e, phase)
        W = self.R @ X
        if coeff is None:
            coeff = np.linalg.lstsq(W, self.r, rcond=None)[0]
        if cap is not None:
            coeff = bounded(W, self.r, coeff, cap)
        y = self.y - X @ coeff
        b = np.linalg.lstsq(self.L @ self.X, self.L @ y, rcond=None)[0]
        raw = y - self.X @ b
        z = self.L @ raw
        q = z @ z
        amp, minor = np.linalg.svd(coeff.reshape(2, 2), compute_uv=False)
        K = projected(coeff, self.t, p, e, phase, PLX)[1]
        mass = calc_mass(p, amp, MASS, PLX)
        params = dict(zip(self.columns, b))
        a = dict(
            period_d=p,
            ecc=e,
            phase=phase,
            A=coeff[0],
            F=coeff[1],
            B=coeff[2],
            G=coeff[3],
            axis_mas=amp,
            axis_ratio=minor / amp,
            K=K,
            dark_mj=mass,
            mass_for_50=calc_mass(p, amp, 50.0, PLX),
            n=len(z),
            dof_null=self.df,
            chi_null=self.chi,
            chi=q,
            gain=self.chi - q,
            cap=cap,
            fitted_plx=PLX + params.get("parallax", 0.0),
            pmra_B=float(B["pmra"]) + params.get("B_pm_e", 0.0),
            pmdec_B=float(B["pmdec"]) + params.get("B_pm_n", 0.0),
        )
        for tag in ["A", "B", "IR"]:
            mask = self.part == tag
            if mask.any():
                a["chi_" + tag] = z[mask] @ z[mask]
                a["rms_" + tag] = np.sqrt(np.mean(raw[mask] ** 2))
        return a, params, raw

    def peak(self, start=480.0, end=1200.0, e=0.0, phase=0.0):
        p = np.linspace(start, end, 421)
        gain, c = self.grid(p, e, phase)
        k = np.argmax(gain)
        opt = minimize_scalar(
            lambda t: -self.grid([t], e, phase)[0][0],
            bounds=(p[max(k - 1, 0)], p[min(k + 1, len(p) - 1)]),
            method="bounded",
        )
        return self.fit(opt.x, e, phase)[0]


def bounded(W, r, c, cap):
    # Euclidean projection onto the operator-norm ball within accelerated
    # least squares. All 2-by-2 sky matrices represent projected orbits.
    if np.linalg.norm(c.reshape(2, 2), 2) <= cap:
        return c.copy()
    H = W.T @ W
    g = W.T @ r
    v = np.linalg.eigvalsh(H)
    ratio = (np.sqrt(v[-1]) - np.sqrt(v[0])) / (np.sqrt(v[-1]) + np.sqrt(v[0]))
    last = c.copy()
    x = last
    for i in range(400):
        u, s, vt = np.linalg.svd((x - (H @ x - g) / v[-1]).reshape(2, 2))
        f = ((u * np.minimum(s, cap)) @ vt).ravel()
        if np.linalg.norm(f - last) < 1.0e-9:
            return f
        x = f + ratio * (f - last)
        last = f
    raise ValueError("cap convergence")


def run():
    out = []
    for args in [
        dict(sample="sky"),
        dict(sample="ir"),
        dict(),
        dict(gaia_err="null"),
        dict(gaia_err="null", rho=0.5),
        dict(rho=0.5),
        dict(nuisance="scan"),
        dict(nuisance="quadratic"),
        dict(pm="free"),
        dict(err="constant"),
        dict(err="calibrated"),
        dict(err="calibrated", profile="gauss"),
        dict(bands="Ks J Y"),
        dict(omit="last"),
        dict(plx="free"),
        dict(side="A"),
    ]:
        f = Fit(**args)
        r = f.peak()
        print(
            args,
            *[
                round(r[t], 3)
                for t in ("period_d", "axis_mas", "dark_mj", "K", "chi_null", "chi", "gain")
            ],
            flush=True
        )
        out.append(dict(**f.options, **r))
    save("results/al_circular.csv", out)


if __name__ == "__main__":
    run()
