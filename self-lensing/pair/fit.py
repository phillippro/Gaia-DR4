"""Gaia epoch AL + multi-instrument RV + finite-exposure photometric Bayesian model."""

import ctypes as C
import os
import subprocess
import sys
import tempfile
from functools import lru_cache

import emcee
import numpy as np
import pandas as pd

from transit import blocks, root, targets

names = [
    "P",
    "T",
    "h",
    "k",
    "abs_cos",
    "node",
    "K",
    "M1",
    "R1",
    "ast_jitter",
    "ground_jitter",
    "radius_trial",
    "beta_G",
    "u",
]
derived = [
    "lnAL",
    "retrograde",
    "plx_fit",
    "lnRV",
    "gamma_gaia",
    "gamma_apo",
    "gamma_neid",
    "M2",
    "a",
    "tc",
    "occ",
    "b",
    "b_occ",
    "tau",
    "tau_occ",
    "A0",
    "tp",
    "R2",
    "z",
    "a1",
    "e",
    "D",
    "H",
    "Do",
    "Ho",
]


@lru_cache(maxsize=1)
def native():
    with tempfile.TemporaryDirectory() as d:
        lib = d + "/binary.so"
        subprocess.run(
            [
                os.getenv("CXX", "g++"),
                "-O3",
                "-fPIC",
                "-std=c++17",
                "-shared",
                str(root / "binary.cpp"),
                "-o",
                lib,
            ],
            check=True,
        )
        fn = C.CDLL(lib).batch
        fn.argtypes = [C.c_int] * 3 + [
            C.c_void_p,
            C.c_int,
            C.c_void_p,
            C.c_int,
            C.c_void_p,
            C.c_void_p,
            C.c_void_p,
        ]
        fn.restype = None
        return fn


def rvdata(folder, A, printed=False):
    g = pd.read_csv(folder / "rv.csv")
    g = g[g.use & ~g.rv_assumed_sb2]
    a = g[["btjd_tdb", "radial_velocity", "radial_velocity_error"]].to_numpy()
    y = np.c_[a, np.zeros(len(a))]
    if A:
        f = pd.read_csv(folder / "ground_bjd.csv")
        t = f.jd.to_numpy() - 2457000 if printed else f.btjd_tdb.values
        y = np.vstack(
            (
                y,
                np.c_[
                    t,
                    f.radial_velocity,
                    f.radial_velocity_error,
                    np.where(f.instrument == "APOGEE", 1, 2),
                ],
            )
        )
    return np.ascontiguousarray(y, float)


class Joint:
    def __init__(self, star, mode=1, redscale=1.0, printed=False, raw=False):
        self.A = A = star == "A"
        self.star = star
        self.mode = mode
        self.tess = np.ascontiguousarray(
            blocks(star, redscale=redscale) if mode else np.zeros(1)
        )
        folder = root / "astrometry" / targets[star]
        a = pd.read_csv(folder / "ast_transit.csv")
        self.ast = np.ascontiguousarray(
            np.c_[
                a.btjd_tdb,
                a.sina,
                a.cosa,
                a.dt_tcb / 365.25,
                a.parallax_factor_al,
                a.centroid_pos_al,
                a.sigma_al,
            ]
        )
        if not raw:
            bias = pd.read_csv(folder / "gaia_source.csv").tentative_parallax_bias.iloc[
                0
            ]
            self.ast[:, 5] -= bias * self.ast[:, 4]
        self.rv = rvdata(folder, A, printed)
        if A:
            vals = [
                10.29858,
                3266.8142,
                0.0134,
                -0.0094,
                0.012,
                281,
                73.03,
                0.65,
                0.65,
                0.007,
                0.080,
                0.011,
                0.006,
                0.62,
            ]
            scl = [
                0.000018,
                0.002,
                0.0007,
                0.0007,
                0.004,
                1,
                0.06,
                0.05,
                0.045,
                0.009,
                0.04,
                0.003,
                0.003,
                0.08,
            ]
        else:
            vals = [
                16.618589,
                3679.654413,
                0.000,
                -0.001,
                0.020,
                270,
                63.0,
                0.92,
                0.96,
                0.009,
                0.0,
                0.0,
                0.002,
                0.52,
            ]
            scl = [
                0.00012,
                0.018,
                0.009,
                0.014,
                0.012,
                2.0,
                1.2,
                0.074,
                0.070,
                0.009,
                0.0,
                0.0,
                0.003,
                0.08,
            ]
            if mode == 0:
                vals[4] = 0.065
                scl[:2] = [0.0012, 0.3]
                scl[4] = 0.03
        self.init = np.array(vals)
        self.sc = np.array(scl)
        self.active = np.where(self.sc > 0)[0]
        self.lo = np.array(
            [
                vals[0] - 0.026,
                vals[1] - (0.5 if A else 4.0),
                -0.25,
                -0.25,
                0.0,
                215.0,
                40.0,
                0.38,
                0.32,
                0.0001,
                0.005 if A else -1.0,
                0.0045 if A else -1.0,
                0.0,
                0.20,
            ]
        )
        self.hi = np.array(
            [
                vals[0] + 0.026,
                vals[1] + (0.5 if A else 4.0),
                0.25,
                0.25,
                0.24,
                335.0,
                95.0,
                1.37,
                1.5,
                0.10,
                0.8,
                0.019,
                0.04,
                0.94,
            ]
        )
        self.mean = self.init.copy()
        # Independent external stellar scales. Prior widths allow catalogue systematics.
        self.mean[2:4] = 0.0
        self.mean[9:11] = 0.0
        self.mean[12] = 0.006 if A else 0.0
        self.err = np.array(
            [
                np.inf,
                np.inf,
                0.05,
                0.05,
                np.inf,
                np.inf,
                np.inf,
                0.055 if A else 0.076,
                0.05 if A else 0.075,
                0.030,
                0.18,
                np.inf,
                0.004 if A else 0.006,
                0.08,
            ]
        )

    def physical(self, z):
        x = np.broadcast_to(self.init, (len(z), 14)).copy()
        x[:, self.active] += z * self.sc[self.active]
        return x

    def model(self, x):
        x = np.ascontiguousarray(x, dtype=float)
        b = np.zeros((len(x), 25))
        native()(
            len(x),
            int(self.A),
            self.mode,
            x.ctypes.data,
            len(self.ast),
            self.ast.ctypes.data,
            len(self.rv),
            self.rv.ctypes.data,
            self.tess.ctypes.data,
            b.ctypes.data,
        )
        return b

    def logp(self, z):
        x = self.physical(z)
        ok = np.all((x > self.lo) & (x < self.hi), 1)
        if self.mode and not self.A:
            # Local ephemeris mode, not a search prior for the entire RV posterior.
            delta = x[:, 1] - self.init[1]
            dp = x[:, 0] - self.init[0]
            ok &= (abs(delta - 133 * dp) < 0.12) & (abs(delta + 41 * dp) < 0.12)
        if self.mode and self.A:
            ok &= abs(x[:, 1] - 3266.8142) < 0.12
        ans = np.full(len(x), -np.inf)
        if not ok.any():
            return ans
        v = x[ok]
        r = self.model(v)
        ll = r[:, 0] + r[:, 3] - 0.5 * np.sum(((v - self.mean) / self.err) ** 2, axis=1)
        if self.mode:
            D, H, Do, Ho = r[:, 21:].T
            if self.mode == 1:
                ll += 0.5 * D**2 / (H + 2000**-2) - 0.5 * np.log1p(H * 2000**2)
            if self.mode in [2, 3]:
                amp = r[:, 15] * (0.9958 if self.A else 1.0)
                ll += amp * D - 0.5 * amp**2 * H
            if self.A:
                ll += 0.5 * Do**2 / (Ho + 6000**-2) - 0.5 * np.log1p(Ho * 6000**2)
                ll[r[:, 12] >= 1.0] = -np.inf
            if self.mode != 4:
                ll[r[:, 11] >= 1.0] = -np.inf
        if self.mode == 2:
            ll[r[:, 7] >= 1.44] = -np.inf
        ans[ok] = ll
        return ans

    def frame(self, z, seed=42):
        x = self.physical(z)
        r = self.model(x)
        df = pd.DataFrame(np.c_[x, r], columns=names + derived)
        g = np.random.default_rng(seed)
        df["inclination"] = np.degrees(
            np.arccos(
                df.abs_cos * np.where(g.random(len(df)) < df.retrograde, -1.0, 1.0)
            )
        )
        df["D_h"] = 48 * df.tau * np.sqrt((1 - df.b**2).clip(lower=0))
        df["D_occ_h"] = 48 * df.tau_occ * np.sqrt((1 - df.b_occ**2).clip(lower=0))
        df["omega"] = np.degrees(np.arctan2(df.k, df.h)) % 360
        df["A_disk_ppm"] = df.A0 * (1 - df.u / 3)
        df["peak_phys"] = (
            df.A0
            * (1 - df.u + df.u * np.sqrt((1 - df.b**2).clip(lower=0)))
            * (df.b < 1.0)
        )
        if self.mode:
            df["amp_free"] = g.normal(
                df.D / (df.H + 2000**-2), 1 / np.sqrt(df.H + 2000**-2)
            )
            df["peak_free"] = df.amp_free * (
                1 - df.u + df.u * np.sqrt((1 - df.b**2).clip(lower=0))
            )
            if self.A:
                df["depth_occ"] = g.normal(
                    df.Do / (df.Ho + 6000**-2), 1 / np.sqrt(df.Ho + 6000**-2)
                )
            am = df.A0 * (0.9958 if self.A else 1.0)
            df["lnL_gain"] = df.D * am - 0.5 * df.H * am**2
        return df


def draw(cfg):
    star, mode, flag, n, rep = cfg
    tag = star + str(mode) + flag
    fit = Joint(
        star,
        mode,
        redscale=2 if flag == "red" else (0 if flag == "white" else 1),
        printed=flag == "jd",
        raw=flag == "raw",
    )
    seed = 187 + 903 * rep + ord(star) + 100 * mode
    np.random.seed(seed)
    steps = n
    nd = len(fit.active)
    walkers = 48
    p = np.random.normal(0, 0.37, size=(walkers, nd))
    if star == "B" and mode == 0:
        p[:, :2] *= 2
    if star == "B" and mode:
        p[:, 1] *= 1.9
    for i in range(40):
        bad = ~np.isfinite(fit.logp(p))
        if not bad.any():
            break
        p[bad] *= 0.55
    assert not bad.any()
    s = emcee.EnsembleSampler(
        walkers,
        nd,
        fit.logp,
        vectorize=True,
        moves=[(emcee.moves.DEMove(), 0.7), (emcee.moves.StretchMove(), 0.3)],
    )
    s.run_mcmc(p, steps, progress=False)
    chain = s.get_chain(discard=steps // 2)
    ac = emcee.autocorr.integrated_time(chain, tol=0, quiet=True)
    np.savez_compressed(
        root / "chains" / f"chain_{tag}_{rep}.npz",
        chain=chain[::6].astype("f4"),
        ac=ac,
        accept=np.mean(s.acceptance_fraction),
        lnp=s.get_log_prob(discard=steps // 2)[::6],
    )
    df = fit.frame(chain.reshape((-1, nd))[::13], seed)
    print(
        tag,
        rep,
        np.round([np.mean(s.acceptance_fraction), np.max(ac)], 3),
        df[
            [
                "P",
                "tc",
                "b",
                "M2",
                "e",
                "K",
                "retrograde",
                "ground_jitter",
                "D_h",
                "peak_phys",
            ]
            + (["peak_free"] if mode else [])
        ]
        .median()
        .round(6)
        .to_dict(),
        flush=True,
    )


if __name__ == "__main__":
    from multiprocessing import Pool

    (root / "chains").mkdir(exist_ok=True)
    jobs = sys.argv[1:] or [
        "A0",
        "B0",
        "A1",
        "B1",
        "A2",
        "B2",
        "B3",
        "A4",
        "A1red",
        "B1red",
        "A1jd",
        "A1white",
        "B1white",
        "A1raw",
        "B1raw",
    ]
    with Pool(int(os.getenv("NWORK", "5"))) as pool:
        pool.map(
            draw,
            [
                (k[0], int(k[1]), k[2:], int(os.getenv("STEPS", "4800")), i)
                for k in jobs
                for i in range(int(os.getenv("REPS", "2")))
            ],
            chunksize=1,
        )
