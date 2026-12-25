"""A single primary reflex orbit shared by CLS velocities, Gaia scans and Hipparcos positions."""
import ctypes
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "selection"))
from baseline_native import hip_projection, reference

TAU = 2.0 * np.pi
JREF = 2457936.875
DAYS = 365.25
AU = 149597870700.0
MJ = 1047.35
HD = (26161, 33636, 68988)
OUT = HERE / "results"
INPUT = HERE / "inputs"
PHYSICAL = "period e omega tp K cosi node j_gaia j0 j1 j2 pi_days ei wi tpi Ki".split()
LINEAR = "ll_rv ll_sky q_rv q_sky v0 v1 v2 activity_s activity_c x dx y dy parallax field".split()
# Only for initialization and choosing the unwrapped periapsis interval
TP0 = {26161: 2459763.0, 33636: 2457526.0, 68988: 2453247.0}
TINNER = 2455000.0
ACTIVITY = 1922.270799


def input_table(name):
    return pd.read_table(INPUT / (name + ".tsv"), float_precision="round_trip")


def compile_library(folder):
    cc = shutil.which("cc")
    if not cc or sys.platform not in ("darwin", "linux"):
        raise RuntimeError("A C99 compiler on macOS or Linux is needed to refit the data")
    lib = Path(folder) / "likelihood.so"
    subprocess.run(
        [
            cc,
            "-O3",
            "-std=c99",
            "-Wall",
            "-Wextra",
            "-fPIC",
            "-dynamiclib" if sys.platform == "darwin" else "-shared",
            str(HERE / "likelihood.c"),
            "-o",
            str(lib),
            "-lm",
        ],
        check=True,
    )
    return lib


def native(lib):
    f = ctypes.CDLL(str(Path(lib).resolve())).evaluate
    data = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
    i = ctypes.c_int
    f.argtypes = [i, data, i, i, data, i, data, i, data, data, data]
    f.restype = None
    return f


def kepler(m, e):
    """Independent Newton implementation for prediction and checking the native code."""
    m = (m + np.pi) % TAU - np.pi
    E = m + 0.85 * e * np.sign(m)
    for _ in range(18):
        r = (E - e * np.sin(E) - m) / (1.0 - e * np.cos(E))
        E -= r
        if np.max(abs(r)) < 1.0e-13:
            break
    if not np.max(abs(E - e * np.sin(E) - m)) < 3.0e-13:
        raise ArithmeticError("Kepler residual")
    return E


def orbital_xy(t, p):
    P, e, w, tp, K = p[:5]
    E = kepler(TAU * ((t - tp) / P), e)
    ca, sa = np.cos(E), np.sin(E)
    b = np.sqrt(1.0 - e * e)
    cw, sw = np.cos(w), np.sin(w)
    x, y = (ca - e) * cw - b * sa * sw, (ca - e) * sw + b * sa * cw
    v = K * b * (b * cw * ca - sw * sa) / (1.0 - e * ca)
    return x, y, v


def axis(p):
    return p[4] * p[0] * 86400.0 * np.sqrt(1.0 - p[1] ** 2) / (TAU * AU * np.sqrt(1.0 - p[5] ** 2))


def scan(data, p):
    x, y, _ = orbital_xy(data[:, 0], p)
    ci, s, c = p[5], np.sin(p[6]), np.cos(p[6])
    return axis(p) * (data[:, 1] * (x * s + y * ci * c) + data[:, 2] * (x * c - y * ci * s))


def initialization(u, t):
    f = np.pi / 2 - u.w
    E = 2.0 * np.arctan2(np.sqrt(1.0 - u.e) * np.sin(f / 2.0), np.sqrt(1.0 + u.e) * np.cos(f / 2.0))
    tp = u.tc - u.per * (E - u.e * np.sin(E)) / TAU
    tp += np.rint((t - tp) / u.per) * u.per
    return [u.per, u.e, u.w, tp, u.k]


def physical(z):
    """Use log pericentre timescale and log(1-e) internally."""
    p = np.zeros((len(z), 16))
    p[:, 0] = np.exp(z[:, 0] - 1.5 * z[:, 1])
    p[:, 1] = 1.0 - np.exp(z[:, 1])
    p[:, 2:4] = z[:, 2:4]
    p[:, 4] = np.exp(z[:, 4])
    p[:, 5:7] = z[:, 5:7]
    p[:, 7:11] = np.exp(z[:, 7:11])
    if z.shape[1] > 11:
        p[:, 11:] = z[:, 11:]
        p[:, [11, 15]] = np.exp(z[:, [11, 15]])
    return p


def transform(p):
    x = np.array(p, copy=True)
    x[..., 1] = np.log1p(-p[..., 1])
    x[..., 0] = np.log(p[..., 0]) + 1.5 * x[..., 1]
    x[..., 4] = np.log(p[..., 4])
    x[..., 7:11] = np.log(p[..., 7:11])
    if x.shape[-1] > 11:
        x[..., [11, 15]] = np.log(p[..., [11, 15]])
    return x


def prior(hd, x, p):
    """Uniform eccentricity and mean phase at a fixed epoch, log P, log K, isotropic."""
    lo, hi = (4.0, 8.0) if hd == 33636 else (10.0, 500.0)
    ok = (
        (p[:, 0] > lo * DAYS)
        & (p[:, 0] < hi * DAYS)
        & (p[:, 1] > 0.0)
        & (p[:, 1] < 0.99)
        & (abs(p[:, 3] - TP0[hd]) < 0.5 * p[:, 0])
        & (p[:, 4] > 10.0)
        & (p[:, 4] < 3000.0)
        & (abs(p[:, 5]) < 1.0)
        & (p[:, 7] > 0.001)
        & (p[:, 7] < 2.0)
        & np.all((p[:, 8:11] > 0.25) & (p[:, 8:11] < 100.0), axis=1)
    )
    lp = x[:, 1] - np.log(p[:, 0])
    if hd == 68988:
        ok &= (
            (p[:, 11] > 6.25)
            & (p[:, 11] < 6.30)
            & (p[:, 12] > 0.0)
            & (p[:, 12] < 0.8)
            & (abs(p[:, 14] - TINNER) < 0.5 * p[:, 11])
            & (p[:, 15] > 100.0)
            & (p[:, 15] < 300.0)
        )
        lp -= x[:, 11]
    return np.where(ok, lp, -np.inf)


def time_astro(t):
    # Convert Gaia's TCB and Hipparcos Julian epochs to approximate TDB.
    jd = JREF + DAYS * t
    return jd - 1.550519768e-8 * (jd - 2443144.5003725) - 6.55e-5 / 86400.0


class Geometry:
    def set_geometry(self, h, g, b, mode, frame, field):
        self.gaia = g
        s, c, t = np.sin(g.psi), np.cos(g.psi), g.t
        mu = t * (h.pmra_hg * s + h.pmdec_hg * c)
        y = g.y - g.perspective - g.pf * h.tentative_parallax_bias - mu
        self.sky = np.ascontiguousarray(
            np.column_stack(
                [
                    time_astro(t),
                    y,
                    g.error ** 2,
                    s,
                    t * s,
                    c,
                    t * c,
                    g.pf,
                    g.template * float(field),
                ]
            )
        )
        pos, L, cov = reference(h)
        self.L = L
        self.frame = frame
        self.W = np.linalg.inv(np.linalg.cholesky(cov + np.eye(2) * frame ** 2))
        self.pos = pos + np.array([h.pmra_hg, h.pmdec_hg])
        a = np.array([[1.0 / L[0], -1.0, 0.0, 0.0], [0.0, 0.0, 1.0 / L[1], -1.0]])
        self.hw = np.ascontiguousarray(self.W @ np.column_stack([self.pos, a, np.diag(1.0 / L)]))
        tt, east, north, B = hip_projection(h, b[b.hip_id == h.hip_id])
        self.hip = np.ascontiguousarray(np.column_stack([time_astro(tt), east, north, B.T]))
        if mode != "joint":
            self.hip = self.hip[:0]
        if mode == "rv":
            self.sky = self.sky[:0]


class Target(Geometry):
    def __init__(
        self,
        hd,
        lib=None,
        *,
        mode="joint",
        frame=0.05,
        field=True,
        activity=ACTIVITY,
        secular=False,
        omit=None,
        nightly=False,
        hires=None,
        extra=None
    ):
        if hd not in HD or mode not in ("joint", "gaia", "rv"):
            raise ValueError("Check target or mode")
        self.hd = hd
        self.mode = mode
        self.f = native(lib) if lib else None
        self.inner = hd == 68988
        self.n = 16 if self.inner else 11
        self.extra = extra
        if extra is not None:
            if self.inner or hd != 26161 or extra <= 0.0:
                raise ValueError("Extra scatter is for HD 26161")
            if lib:
                self.broad = ctypes.CDLL(str(Path(lib).resolve())).broad_visit
                data = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
                self.broad.argtypes = [
                    ctypes.c_int,
                    data,
                    ctypes.c_int,
                    data,
                    data,
                    ctypes.c_double,
                    data,
                ]
                self.broad.restype = None
        self.h = h = input_table("stars").set_index("hd").loc[hd]

        def rows(key):
            z = input_table(key)
            return z[z.hd == hd].copy()

        u = rows("starts")
        r = rows("rv")
        self.cut = r.jd.max()
        if hires is not None:
            if hires not in ("full", "early", "raw"):
                raise ValueError("HIRES source")
            b = rows("hires")
            if hires == "early":
                b = b[~b.later]
            v, s = ("RV", "e_RV") if hires == "raw" else ("RVcor", "e_RVcor")
            new = b.rename(columns={"BJD": "jd", v: "mnvel", s: "errvel", "S-value": "sval"})
            r = (
                pd.concat([r[~r.tel.isin(["j", "k"])], new[r.columns]])
                .sort_values("jd")
                .reset_index(drop=True)
            )
        self.activity = activity if self.inner else None
        self.instruments = sorted(r.tel.unique())
        if len(self.instruments) != 3:
            raise ValueError("Check velocity offsets")
        if nightly:
            r = (
                r.assign(day=np.floor(r.jd))
                .groupby(["tel", "day"], as_index=False)
                .agg(
                    {
                        "jd": "mean",
                        "mnvel": "mean",
                        "errvel": lambda s: np.sqrt(np.sum(s * s)) / len(s),
                    }
                )
            )
        if omit is not None:
            r = r[~r.index.isin(omit)]
        self.rvtable = r
        tel = np.array([self.instruments.index(k) for k in r.tel])
        self.slope = (
            0.02298 * ((h.pmra_hg ** 2 + h.pmdec_hg ** 2) * 1.0e-6) * 1000.0 / h.parallax_gaia
            if secular
            else 0.0
        )
        a = self.act(r.jd.values)
        self.rv = np.ascontiguousarray(
            np.column_stack(
                [r.jd, r.mnvel - self.slope * (r.jd - JREF) / DAYS, r.errvel ** 2, tel, a]
            )
        )
        g = rows("gaia")
        self.set_geometry(h, g, input_table("hip"), mode, frame, field)
        seed = initialization(u[u.status != "A"].iloc[-1], TP0[hd]) + [
            0.2,
            1.0,
            0.045,
            4.0,
            4.0,
            4.0,
        ]
        if self.inner:
            seed += initialization(u.iloc[0], TINNER)
        self.start = transform(np.array(seed, dtype=float))
        if any(
            not np.all(np.isfinite(x)) for x in (self.rv, self.sky, self.hip, self.hw, self.start)
        ):
            raise ValueError("Non-finite inputs")

    def act(self, time):
        if not self.activity:
            return np.zeros((len(time), 2))
        a = TAU * (time - JREF) / self.activity
        return np.column_stack([8.0 * np.sin(a), 8.0 * np.cos(a)])

    def evaluate(self, p):
        q = np.zeros((len(p), 15))
        if p.shape != (len(p), 16):
            raise ValueError("Wrong parameter vector")
        self.f(
            len(q),
            np.ascontiguousarray(p, dtype="d"),
            self.inner,
            len(self.rv),
            self.rv,
            len(self.sky),
            self.sky,
            len(self.hip),
            self.hip,
            self.hw,
            q,
        )
        if self.extra is not None:
            increments = np.zeros((len(p), 1))
            self.broad(
                len(p),
                np.ascontiguousarray(p, dtype="d"),
                len(self.rv),
                self.rv,
                q,
                self.extra,
                increments,
            )
            q[:, 0] += increments[:, 0]
        return q

    def density(self, x, temperature=1.0):
        p = physical(x)
        result = prior(self.hd, x, p)
        take = np.isfinite(result)
        if take.any():
            val = self.evaluate(p[take])
            result[take] += val[:, :2].sum(1) / temperature
        if not np.all(np.isfinite(result) | np.isneginf(result)):
            raise ArithmeticError("Likelihood evaluation failed")
        return result

    def design(self, p):
        """Explicit designs, independent of the C normal equations."""
        rv = self.rv
        idx = rv[:, 3].astype(int)
        model = orbital_xy(rv[:, 0], p)[2]
        if self.inner:
            model += orbital_xy(rv[:, 0], p[11:])[2]
        sigma = np.sqrt(rv[:, 2] + p[8 + idx] ** 2)
        A = np.column_stack((np.eye(3)[idx], rv[:, 4:]))
        yield A, rv[:, 1] - model, sigma, np.eye(5)[3:]
        if not len(self.sky):
            return
        g = self.sky
        A = g[:, 3:].copy()
        A[:, 4] += scan(g[:, [0, 3, 5]], p)
        y = g[:, 1]
        sigma = np.sqrt(g[:, 2] + p[7] ** 2)
        if len(self.hip):
            al = self.hip[:, 3:].T @ scan(self.hip, p)
            w = self.hw
            A = np.vstack((A, np.column_stack((w[:, 1:5], w[:, 5:] @ al, np.zeros(2)))))
            y = np.r_[y, w[:, 0]]
            sigma = np.r_[sigma, 1.0, 1.0]
        yield A, y, sigma, np.eye(6)[5:]

    def independent(self, p):
        """Return log density pieces, linear means, errors and normalized residuals."""
        out = np.zeros(15)
        diagnostics = []
        for j, (A, y, sigma, I) in enumerate(self.design(p)):
            D = np.vstack((A / sigma[:, None], I))
            Y = np.r_[y / sigma, np.zeros(len(I))]
            Q, R = np.linalg.qr(D, mode="reduced")
            theta = np.linalg.solve(R, Q.T @ Y)
            r = Y - D @ theta
            U = np.linalg.inv(R)
            out[j + 2] = r @ r
            out[j] = -0.5 * out[j + 2] - np.log(sigma).sum() - np.log(abs(np.diag(R))).sum()
            out[4 + j * 5 : 4 + j * 5 + len(theta)] = theta
            diagnostics.append((r[: len(y)], sigma, U))
        return out, diagnostics
