"""Orbit, absolute SED and both conjunctions of TIC 63082902. Units as in ../fit.py."""

import ctypes as ct
import os, sys, subprocess, tempfile, time
from pathlib import Path
from functools import lru_cache
import numpy as np, pandas as pd
import emcee

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from fit import Joint, names, derived

out = here / "results"
chains = here / "chains"
EARTH = 6371.0 / 695700.0


@lru_cache(None)
def kernel():
    with tempfile.TemporaryDirectory() as temp:
        lib = Path(temp) / "forward.so"
        subprocess.run(
            [
                os.getenv("CXX", "g++"),
                "-O3",
                "-fPIC",
                "-std=c++17",
                "-shared",
                str(here / "forward.cpp"),
                "-o",
                str(lib),
            ],
            check=True,
        )
        lib = ct.CDLL(str(lib))
        assert lib.load_lens(os.fsencode(here / "lens/grid.bin")) == 1
        fn = lib.forward
        fn.argtypes = [
            ct.c_int,
            ct.c_int,
            ct.c_void_p,
            ct.c_int,
            ct.c_void_p,
            ct.c_int,
            ct.c_void_p,
            ct.c_void_p,
            ct.c_void_p,
        ]
        fn.restype = None
        return fn


def evaluate_orbit(j, x, fine=0):
    b = np.zeros((len(x), 27))
    x = np.ascontiguousarray(x, float)
    assert x.shape == (len(x), 18)
    kernel()(
        len(x),
        fine,
        x.ctypes.data,
        len(j.ast),
        j.ast.ctypes.data,
        len(j.rv),
        j.rv.ctypes.data,
        j.tess.ctypes.data,
        b.ctypes.data,
    )
    return b


def mass(x):
    P, T, h, k, ci, node, K, m = x[:, :8].T
    a1 = (
        K
        * P
        * 86400
        * np.sqrt((1 - h * h - k * k) / (1 - ci * ci))
        / (2 * np.pi * 149597870.7)
    )
    f = a1**3 * (365.2568983 / P) ** 2 / m
    q = 1.45
    for i in range(6):
        g = q**3 / (1 + q) ** 2
        q = q - (g - f) * q * (1 + q) / g / (3 + q)
    return m * q


# Dimensionless inputs are transformed linearly. Keep the radius prior flat in radius.
classes = [
    "joint",
    "forecast",
    "flex",
    "weak",
    "weak0",
    "strict",
    "noUV",
    "spot",
    "red",
    "geometry",
    "uvfree",
    "inflated",
]


class System:
    def __init__(self, tag):
        assert tag in classes
        self.tag = tag
        self.dyn = Joint("A", redscale=2 if tag == "red" else 1.0)
        self.keys = names[:12] + [
            "u",
            "v",
            "plx",
            "T1",
            "T2",
            "EBV",
            "exNUV",
            "cal",
            "area",
            "exFUV",
        ]
        self.center = np.array(
            [
                10.29858,
                3266.8152,
                0.01293,
                -0.00936,
                0.010,
                279.9,
                73.05,
                0.65,
                0.650,
                0.015,
                0.068,
                0.0086,
                0.48,
                0.16,
                7.222,
                4350.0,
                11550.0,
                0.037,
                110.0,
                1.0,
                0.0,
                0.0,
            ]
        )
        self.step = np.array(
            [
                0.000017,
                0.0011,
                0.00036,
                0.00039,
                0.004,
                1.2,
                0.04,
                0.055,
                0.022,
                0.009,
                0.02,
                0.0005,
                0.10,
                0.1,
                0.011,
                70.0,
                400.0,
                0.013,
                21.0,
                0.05,
                0.07,
                4.0,
            ]
        )
        self.low = np.array(
            [
                10.297,
                3266.75,
                -0.05,
                -0.05,
                0,
                230,
                68,
                0.38,
                0.45,
                0.0001,
                0.005,
                0.003,
                0.01,
                -0.3,
                7.05,
                4000.0,
                7000.0,
                0.0,
                0.0,
                0.65,
                0.0,
                0.0,
            ]
        )
        self.hi = np.array(
            [
                10.30,
                3266.87,
                0.05,
                0.05,
                0.035,
                325,
                79,
                1.20,
                0.88,
                0.10,
                0.8,
                0.024,
                0.98,
                0.85,
                7.4,
                5100.0,
                25000.0,
                0.054,
                650,
                1.35,
                0.55,
                100.0,
            ]
        )
        self.mu = self.center.copy()
        self.s = np.full(len(self.center), np.inf)
        for k, a, b in [
            (2, 0, 0.05),
            (3, 0, 0.05),
            (7, 0.65, 0.055),
            (9, 0, 0.030),
            (10, 0, 0.18),
            (12, 0.48, 0.10),
            (13, 0.16, 0.10),
            (15, 4403.0, 130.0),
            (18, 0, 150.0),
            (19, 1, 0.05),
            (20, 0, 0.18),
            (21, 0, 15.0),
        ]:
            self.mu[k] = a
            self.s[k] = b
        if tag.startswith("weak"):
            self.s[7] = np.inf
        self.uv = "none" if tag in ("geometry", "noUV") else "both"
        if tag == "strict" or self.uv == "none":
            self.center[18] = 0.0
            self.step[18] = 0.0
        if tag == "strict":
            self.center[16] = 12100
        if tag == "spot":
            self.low[15] = 4120
            self.center[20] = 0.09
            self.center[15] += 60.0
        else:
            self.step[20] = 0
        if tag in ("uvfree", "inflated"):
            self.center[21] = 5.0
        else:
            self.step[21] = 0.0
        if tag == "inflated":
            # Alternative hypothesis with UV contamination in BOTH GALEX bands.
            # This radius prior is a stress test, not an independent datum.
            self.center[[11, 16, 18, 21]] = [1.54 * EARTH, 8000.0, 160.0, 19.0]
            self.mu[11] = 1.54 * EARTH
            self.s[11] = 0.07 * EARTH
            self.low[16] = 6000.0
        if tag == "geometry":
            self.step[[16, 19]] = 0
            self.step[11] = 0.002
        self.active = np.where(self.step > 0)[0]
        self.n = len(self.active)

    def params(self, z):
        x = np.tile(self.center, (len(z), 1))
        x[:, self.active] += z * self.step[self.active]
        return x

    def eval(self, z, frame=False, seed=112358, fine=0):
        from sed import evaluate

        xx = self.params(z)
        ans = np.full(len(z), -np.inf)
        ok = (
            (xx[:, self.active] > self.low[self.active])
            & (xx[:, self.active] < self.hi[self.active])
        ).all(axis=1)
        ok &= (xx[:, 12] + xx[:, 13] < 1) & (xx[:, 12] + 2 * xx[:, 13] > 0)
        if not np.any(ok):
            return ans
        x = xx[ok]
        m2 = mass(x)
        m1, r1, _, _, r2, u, v, plx, t1, t2, eb, nuv, cal, area, fuv = x[:, 7:].T
        geom = self.tag == "geometry"
        args = (t1, r1, t2, r2, m2, eb, 1000 / plx)
        opts = dict(
            feh=-0.081, uv=self.uv, m1=m1, nuv_extra=nuv, fuv_extra=fuv, return_g=True
        )
        if geom:
            # Negligible WD broad-band component in this diagnostic, condition only on primary SED.
            args = (
                t1,
                r1,
                t2,
                np.zeros_like(r2) + 0.0086,
                m2 * 0 + 1.07,
                eb,
                1000 / plx,
            )
        sed, beta, fu, nu, logg, bg = evaluate(
            *args, spot_area=area if self.tag == "spot" else 0.0, **opts
        )
        if self.tag == "spot":
            b0 = evaluate(*args, **opts)[1]
            contrast = beta / (1 - beta) * (1 - b0) / b0
        else:
            contrast = np.ones(len(x))
        if geom:
            beta = beta * 0 + 0.0036
            bg = bg * 0 + 0.006
        bt = cal * beta / (1 - beta + cal * beta)
        bg = cal * bg / (1 - bg + cal * bg)
        pars = np.c_[x[:, :12], bg, u, v, bt, plx, contrast]
        b = evaluate_orbit(self.dyn, pars, fine)
        lbase = (
            sed
            + b[:, 0]
            + b[:, 3]
            - 0.5 * np.sum(((x - self.mu) / self.s) ** 2, axis=1)
        )
        D, H, E, F = b[:, 21:25].T
        dep = 1e6 * bt
        locc = E * dep - 0.5 * F * dep**2
        if geom:
            locc = 0.5 * E**2 / (F + 6000**-2) - 0.5 * np.log1p(F * 6000**2)
        lfront = D - 0.5 * H
        if self.tag in ("forecast", "weak0"):
            lfront = D * 0
        if self.tag == "flex":
            # Additional shared pulse-shaped signal with a Gaussian scale of 700 ppm.
            var = (700 / np.maximum(1, abs(b[:, 15]))) ** 2
            lfront += 0.5 * (D - H) ** 2 * var / (1 + H * var) - 0.5 * np.log1p(H * var)
        ln = lbase + locc + lfront
        good = (b[:, 11] < 1) & (b[:, 12] < 1) & np.isfinite(ln)
        ans[ok] = np.where(good, ln, -np.inf)
        if not frame:
            return ans
        assert good.all() and ok.all()
        assert np.max(abs(b[:, 7] - m2)) < 1e-7
        d = pd.DataFrame(
            np.c_[x, b],
            columns=self.keys
            + derived[:15]
            + ["peak_phys"]
            + derived[16:]
            + ["RE_R1", "peak_transparent"],
        )
        d["R_earth"] = r2 / EARTH
        d["RE_earth"] = b[:, 25] * r1 / EARTH
        d["D_h"] = 48 * d.tau * np.sqrt(1 - d.b**2)
        d["D_occ_h"] = 48 * d.tau_occ * np.sqrt(1 - d.b_occ**2)
        d["logg"] = logg
        d["FUV"] = fu
        d["NUV"] = nu
        d["contrast"] = contrast
        d["depth_occ"] = dep
        d["beta_G"] = bg
        d["logSED"] = sed
        d["lnposterior"] = ln
        d["LLfront"] = lfront
        d["LLback"] = locc
        d["depth_fit"] = E / F
        d["depth_sigma"] = 1 / np.sqrt(F)
        d["peak_fit"] = d.peak_phys * D / np.maximum(H, 1.0e-14)
        d["peak_sigma"] = abs(d.peak_phys) / np.sqrt(np.maximum(H, 1.0e-14))
        d["resid_z"] = (d.peak_fit - d.peak_phys) / d.peak_sigma
        rng = np.random.default_rng(seed)
        d["peak_draw"] = rng.normal(d.peak_fit, d.peak_sigma)
        d["occ_draw"] = rng.normal(d.depth_fit, d.depth_sigma)
        d["peak_diff"] = d.peak_draw - d.peak_phys
        d["peak_ld"] = (2 * d.RE_R1**2 - (d.R2 / d.R1) ** 2) * 1e6 * (1 - bt) * contrast
        mu = 1 - np.sqrt(1 - d.b**2)
        d["peak_small"] = d.peak_ld * (1 - u * mu - v * mu**2) / (1 - u / 3 - v / 6)
        d["finite_delta"] = d.peak_phys - d.peak_small
        d["occult_delta"] = d.peak_phys - d.peak_transparent
        d["ld_delta"] = d.peak_small - d.peak_ld
        d["point_uniform"] = 2 * d.RE_R1**2 * 1e6 * (1 - bt) * contrast
        d["R_needed"] = r1 * np.sqrt(
            np.maximum(0, d.peak_phys / np.maximum(10, d.peak_fit))
        )
        return d


def trial(job):
    from emcee.autocorr import integrated_time

    tag, rep, n = job
    j = System(tag)
    seed = 9155 + 173 * classes.index(tag) + rep
    np.random.seed(seed)
    nw = 52
    p = np.random.randn(nw, j.n) * 0.58
    for k in range(15):
        bad = ~np.isfinite(j.eval(p))
        if not bad.any():
            break
        p[bad] *= 0.7
    assert not bad.any(), tag
    s = emcee.EnsembleSampler(
        nw,
        j.n,
        j.eval,
        vectorize=True,
        moves=[(emcee.moves.DEMove(), 0.65), (emcee.moves.StretchMove(), 0.35)],
    )
    t = time.time()
    s.run_mcmc(p, n, progress=False)
    c = s.get_chain(discard=n // 2)
    ac = integrated_time(c, tol=0, quiet=True)
    np.savez_compressed(
        chains / f"{tag}_{rep}.npz",
        chain=c[::5].astype("f4"),
        tau=ac,
        acc=np.mean(s.acceptance_fraction),
        steps=n,
    )
    print(
        tag,
        rep,
        round(time.time() - t, 1),
        round(s.acceptance_fraction.mean(), 3),
        round(ac.max(), 2),
        np.round(
            np.median(j.params(c.reshape(-1, j.n)), axis=0)[[7, 8, 11, 15, 16, 18]], 5
        ),
        flush=True,
    )


if __name__ == "__main__":
    from multiprocessing import Pool
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("jobs", nargs="*", default=classes)
    p.add_argument("--n", type=int, default=5200)
    p.add_argument("--workers", type=int, default=7)
    p.add_argument("--reps", type=int, default=2)
    a = p.parse_args()
    chains.mkdir(exist_ok=True)
    kernel()
    with Pool(a.workers) as pool:
        pool.map(
            trial, [(tag, i, a.n) for tag in a.jobs for i in range(a.reps)], chunksize=1
        )
