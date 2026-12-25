"""Orbit model for five wide entries and two alternatives, conditional on identified periods."""
import ctypes
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from kepler_fit import Geometry, TAU, DAYS, AU, JREF, orbital_xy, scan
from posterior import GM_SUN, derive

INPUT = HERE / "inputs"
OUT = HERE / "results"
HD = (142, 62364, 72659, 156279, 204313)
ADDED = (169830, 183263)
# More than 10% fewer distinct (instrument, local night) combinations than visits.
NIGHTLY = (142, 62364, 169830, 183263)
EPOCH = 2455500.0
# Outer companion first. Phase windows are conditional on prior identifications.
PERIODS = {
    142: ((4100.0, 25000.0), (330.0, 370.0)),
    62364: ((3200.0, 9200.0),),
    72659: ((7500.0, 120000.0), (3050.0, 4050.0)),
    156279: ((3050.0, 7800.0), (132.0, 135.0)),
    204313: ((4300.0, 32000.0), (1750.0, 2350.0)),
    169830: ((1250.0, 2450.0), (210.0, 245.0)),
    183263: ((3600.0, 7200.0), (565.0, 690.0)),
}
SHORT = {142: (108.45299, 12.0), 204313: (34.95875, 5.0)}
# See the inventory README for the stellar data and sources.
HOST = {
    142: (1.21, 0.17),
    62364: (1.157, 0.028),
    72659: (1.0531443127, 0.0444456529),
    156279: (0.9598135884, 0.0474055579),
    204313: (1.03, 0.132),
    169830: (1.4066790108, 0.0434849366994),
    183263: (1.17058321076, 0.0460670096404),
}
MODES = {
    "joint": {},
    "wide_frame": {"frame": 0.1},
    "no_binary": {"binary": False},
    "no_short": {"use_short": False},
    "gaia": {"mode": "gaia"},
    "slow_binary": {"shift": -0.8},
    "fast_binary": {"shift": 0.5},
    "gaps": {"gaps": True},
    "nightly": {"nightly": True},
}


def night_id(r):
    # East longitude in degrees. Bins start at local mean noon.
    lon = {"aat": 149.1, "apf": -121.6, "harps_n": -17.88}
    lon.update({k: -155.5 for k in ("k", "j", "hires_post", "hires_pre")})
    lon.update({k: -70.7 for k in ("CORALIE98", "CORALIE07", "harps_pre", "harps_post")})
    if not r.tel.isin(lon).all():
        raise ValueError("Need longitude for each instrument")
    return np.floor(r.jd + r.tel.map(lon) / 360.0).astype(int)


def bin_nights(r):
    q = r.assign(night=night_id(r))
    return (
        q.groupby(["hd", "tel", "night"], as_index=False)
        .agg({"jd": "mean", "rv": "mean", "sigma": lambda x: np.sqrt(np.sum(x * x)) / len(x)})
        .sort_values(["jd", "tel"])
        .reset_index(drop=True)
    )


def data(name):
    return pd.read_table(INPUT / (name + ".tsv"), float_precision="round_trip")


def stellar_pair(n=257, shift=0.0):
    a, b = data("binary").itertuples(index=False)
    cos = np.cos(np.deg2rad(a.dec))
    east = (b.ra - a.ra) * cos * 3600000.0 / a.parallax
    north = (b.dec - a.dec) * 3600000.0 / a.parallax
    velocity = np.array(
        [
            (b.pmra - a.pmra) / a.parallax,
            (b.pmdec - a.pmdec) / a.parallax,
            (b.radial_velocity - a.radial_velocity + shift) * 1000.0 * DAYS * 86400.0 / AU,
        ]
    )
    G = GM_SUN * (DAYS * 86400.0) ** 2 / AU ** 3
    M = HOST[142][0] + 0.59
    bound = 2.0 * G * M / (velocity @ velocity)
    width = np.sqrt(bound ** 2 - east ** 2 - north ** 2)
    if not width > 0.0:
        raise ValueError("Not bound with these velocities")
    z = np.linspace(-width, width, n)
    y = np.empty((n, 6))
    y[:, 0] = east
    y[:, 1] = north
    y[:, 2] = z
    y[:, 3:] = velocity
    return y, G * M, 0.59 / M


def binary_shifts(rv, sky, hip, n=257, shift=0.0):
    """Compute differential stellar reflex motion relative to the J2017.5 tangent."""
    initial, gm, f = stellar_pair(n, shift)

    def rhs(t, flat):
        a = flat.reshape(-1, 6)
        x = a[:, :3]
        force = -gm * x / np.sum(x * x, axis=1, keepdims=True) ** 1.5
        return np.column_stack((a[:, 3:], force)).ravel()

    t = np.r_[rv[:, 0], sky[:, 0], hip[:, 0]]
    year = (t - JREF) / DAYS
    result = np.empty((n, len(t)))
    for sign in [-1.0, 1.0]:
        mask = (year < 0.0) if sign < 0 else (year >= 0.0)
        if not mask.any():
            continue
        times = year[mask]
        sol = solve_ivp(
            rhs,
            (0.0, sign * abs(times).max()),
            initial.ravel(),
            method="DOP853",
            rtol=1.0e-11,
            atol=2.0e-12,
            dense_output=True,
        )
        if not sol.success:
            raise ArithmeticError("Binary propagation failed")
        vec = sol.sol(times).reshape(n, 6, -1)
        delta = vec - initial[:, :, None]
        delta[:, :3] -= times * initial[:, 3:, None]
        delta *= -f
        index = np.flatnonzero(mask)
        for j, i in enumerate(index):
            if i < len(rv):
                result[:, i] = delta[:, 5, j] * AU / (86400.0 * DAYS)
            else:
                l = i - len(rv)
                u, v = sky[l, [3, 5]] if l < len(sky) else hip[l - len(sky), 1:3]
                result[:, i] = delta[:, 0, j] * u + delta[:, 1, j] * v
    return initial[:, 2], result


def elements(days, e, w, tp, K, inc=70.0, node=30.0):
    w = np.deg2rad(w)
    l0 = (TAU * (EPOCH - tp) / days + w + np.pi) % TAU - np.pi
    return [
        np.log(days),
        np.sqrt(e) * np.cos(w),
        np.sqrt(e) * np.sin(w),
        l0,
        np.log(K),
        np.arctanh(np.cos(np.deg2rad(inc))),
        np.deg2rad(node) % TAU,
    ]


def initial(hd):
    if hd in ADDED:
        from kepler_fit import initialization

        q = data("entry_starts")
        rows = q[q.hd == hd].sort_values("pl_index", ascending=False)
        # Handley et al. Table 4 orientations seed one search only. The
        # likelihood uses all the original CLS velocities, without fit priors.
        orientation = {
            169830: ((164.3, 142.4), (151.6, 51.5)),
            183263: ((52.7, 253.9), (51.5, 251.3)),
        }
        x = []
        for r, (inc, node) in zip(rows.itertuples(), orientation[hd]):
            P, e, w, T, K = initialization(r, EPOCH)
            x += elements(P, e, np.rad2deg(w), T, K, inc, node)
        return x
    entries = data("literature")
    lit = entries[entries.hd == hd]

    def row(j):
        u = lit.iloc[j]
        return elements(
            u.days,
            u.e,
            u.omega,
            u.tp + 2400000.0,
            u.K,
            u.i if np.isfinite(u.i) else 70.0,
            u.node if np.isfinite(u.node) else 30.0,
        )

    if hd == 62364:
        return elements(5138.0, 0.607, 1.2, 2457575.0, 170.0, 133.0, 278.4)
    return row(-1) + row(-2)


def native(lib):
    fn = ctypes.CDLL(str(Path(lib).resolve())).system_likelihood
    i = ctypes.c_int
    d = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
    fn.argtypes = [i, d, i, i, i, d, i, d, i, d, d, d, d]
    fn.restype = None
    return fn


class System(Geometry):
    def __init__(
        self,
        hd,
        lib,
        mode="joint",
        frame=0.05,
        binary=True,
        use_short=True,
        field=True,
        null=False,
        shift=0.0,
        gaps=False,
        nightly=False,
    ):
        self.hd = hd
        self.mode = mode
        prefix = "entry_" if hd in ADDED else ""
        self.h = h = data(prefix + "stars").set_index("hd").loc[hd]
        self.bounds = PERIODS[hd][int(null) :]
        self.count = len(self.bounds)
        if self.count == 0:
            raise ValueError("Single orbit control has no second signal")
        self.binary = hd == 142 and binary
        self.shift = shift
        self.use_short = hd in SHORT and use_short
        self.fn = native(lib) if lib else None

        def picked(tag):
            a = data(prefix + tag)
            return a[a.hd == hd]

        self.set_geometry(h, picked("gaia"), data(prefix + "hip"), mode, frame, field)
        r = picked("velocities").copy()
        if gaps:
            if hd != 72659:
                raise ValueError("HARPS-N series only for HD 72659")
            r = (
                pd.concat([r, picked("harps_n")[r.columns]])
                .sort_values(["jd", "tel"])
                .reset_index(drop=True)
            )
        if nightly:
            r = bin_nights(r)
        self.rvdata = r
        self.inst = sorted(r.tel.unique())
        self.nrv = len(self.inst)
        self.centres = r.groupby("tel").rv.median()
        if self.nrv > 5 or (self.nrv == 5 and (self.use_short or self.binary)):
            raise ValueError("Too many instruments")
        rv = r.rv - r.tel.map(self.centres)
        tel = np.array([self.inst.index(v) for v in r.tel])
        extra = np.zeros((len(rv), 2))
        if self.use_short:
            day, sig = SHORT[hd]
            a = TAU * (r.jd - EPOCH) / day
            extra = sig * np.column_stack((np.sin(a), np.cos(a)))
        self.rv = np.ascontiguousarray(np.column_stack((r.jd, rv, r.sigma ** 2, tel, extra)))
        self.los = np.array([0.0, 1.0])
        self.grid = np.zeros((2, len(self.rv) + len(self.sky) + len(self.hip)))
        if self.binary:
            self.los, self.grid = binary_shifts(self.rv, self.sky, self.hip, shift=shift)
        self.k = 7 * self.count
        self.n = self.k + 1 + self.nrv + int(self.binary)
        self.angles = [i for j in range(0, self.k, 7) for i in (j + 3, j + 6)]
        x = initial(hd)[7 * int(null) :]
        self.start = np.array(
            x + [np.log(0.045)] + [np.log(4.0)] * self.nrv + ([0.05] if self.binary else [])
        )
        if not all(
            np.isfinite(q).all()
            for q in (self.rv, self.sky, self.grid, self.hw, self.hip, self.start)
        ):
            raise ArithmeticError("Incomplete data")

    def decode(self, x):
        if x.ndim != 2 or x.shape[1] != self.n:
            raise ValueError("Check parameter count")
        p = np.zeros((len(x), 20))
        lp = np.zeros(len(x))
        ok = np.ones(len(x), bool)
        for j, (lo, hi) in enumerate(self.bounds):
            a = x[:, 7 * j : 7 * j + 7]
            b = p[:, 7 * j : 7 * j + 7]
            days = b[:, 0] = np.exp(a[:, 0])
            e = b[:, 1] = a[:, 1] ** 2 + a[:, 2] ** 2
            w = b[:, 2] = np.arctan2(a[:, 2], a[:, 1])
            b[:, 3] = EPOCH - ((a[:, 3] - w + np.pi) % TAU - np.pi) * days / TAU
            K = b[:, 4] = np.exp(a[:, 4])
            c = b[:, 5] = np.tanh(a[:, 5])
            b[:, 6] = a[:, 6]
            ok &= (
                (e < 0.95)
                & (days > lo)
                & (days < hi)
                & (K > 0.15)
                & (K < 2000.0)
                & (abs(a[:, 5]) < 8.0)
            )
            lp += np.log(np.maximum(1.0 - c * c, 1.0e-30))
        p[:, 14 : 15 + self.nrv] = np.exp(x[:, self.k : self.k + 1 + self.nrv])
        ok &= (
            (p[:, 14] > 0.001)
            & (p[:, 14] < 4.0)
            & np.all((p[:, 15 : 15 + self.nrv] > 0.25) & (p[:, 15 : 15 + self.nrv] < 250.0), axis=1)
        )
        if self.binary:
            ok &= abs(x[:, -1]) < 1.0
            p[:, 19] = (x[:, -1] + 1.0) * 0.5 * (len(self.los) - 1)
            ok &= (p[:, 19] >= 0.0) & (p[:, 19] < len(self.los) - 1)
        return p, np.where(ok, lp, -np.inf)

    def evaluate(self, p):
        if p.shape != (len(p), 20) or (
            self.nrv < 5 and (np.any(p[:, 19] < 0.0) or np.any(p[:, 19] >= len(self.grid) - 1))
        ):
            raise ValueError("Check decoded coordinates")
        out = np.zeros((len(p), 17))
        self.fn(
            len(p),
            np.ascontiguousarray(p, dtype="d"),
            self.count,
            self.nrv,
            len(self.rv),
            self.rv,
            len(self.sky),
            self.sky,
            len(self.hip),
            self.hip,
            self.hw,
            self.grid,
            out,
        )
        return out

    def density(self, x):
        p, v = self.decode(x)
        good = np.isfinite(v)
        if good.any():
            v[good] += self.evaluate(p[good])[:, :2].sum(axis=1)
        return v

    def independent(self, p):
        """Independent QR version for testing, residual checking and optimization."""
        u = p[19] if self.nrv < 5 else 0.0
        j = int(u)
        b = (1.0 - (u - j)) * self.grid[j] + (u - j) * self.grid[j + 1]
        r = self.rv
        idx = r[:, 3].astype(int)
        A = np.column_stack((np.eye(self.nrv)[idx], r[:, 4:]))
        u = r[:, 1] - b[: len(r)]
        points = self.sky[:, [0, 3, 5]]
        al = b[len(r) :].copy()
        for k in range(self.count):
            part = p[7 * k : 7 * k + 7]
            u -= orbital_xy(r[:, 0], part)[2]
            if len(points):
                al[: len(points)] += scan(points, part)
                if len(self.hip):
                    al[len(points) :] += scan(self.hip, part)
        er = np.sqrt(r[:, 2] + p[15 + idx] ** 2)
        results = np.zeros(17)
        res = []

        def fit(A, u, er, I, i):
            D = np.vstack((A / er[:, None], I))
            y = np.r_[u / er, np.zeros(len(I))]
            Q, R = np.linalg.qr(D, mode="reduced")
            mean = np.linalg.solve(R, Q.T @ y)
            v = y - D @ mean
            results[2 + i] = v @ v
            results[i] = -0.5 * results[2 + i] - np.log(er).sum() - np.log(abs(R.diagonal())).sum()
            off = 4 + 6 * i
            results[off : off + len(mean)] = mean
            res.append((v, er))
            return v

        if self.nrv == 5:
            fit(A[:, :5], u, er, np.zeros((0, 5)), 0)
        else:
            fit(A, u, er, np.eye(self.nrv + 2)[-2:], 0)
        g = self.sky
        if len(g):
            B = g[:, 3:].copy()
            B[:, 4] += al[: len(g)]
            y = g[:, 1]
            es = np.sqrt(g[:, 2] + p[14] ** 2)
            if len(self.hip):
                h = self.hip[:, 3:].T @ al[len(g) :]
                W = self.hw
                B = np.vstack((B, np.column_stack((W[:, 1:5], W[:, 5:] @ h, np.zeros(2)))))
                y = np.r_[y, W[:, 0]]
                es = np.r_[es, 1.0, 1.0]
            v = fit(B, y, es, np.eye(6)[5:], 1)
            if len(self.hip):
                results[-1] = np.sum(v[-3:-1] ** 2)
        return results, res
