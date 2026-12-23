"""Cross-check the fast lens kernel by direct integration over individual rays."""

import ctypes as ct
import subprocess
import tempfile
from time import perf_counter
from pathlib import Path
import numpy as np
from scipy.integrate import quad

here = Path(__file__).resolve().parent
libcode = r"""
#include "finite.hpp"
extern "C" void test4(const double *p,int n,double *out) {
    for(int i=0;i<n;i++,p+=5) {
        *out++ = finite4::pulse(p[0],p[1],p[2],p[3],p[4]);
        *out++ = finite4::eclipse(p[0],p[2]);
    }
}
"""


def fast_kernel():
    with tempfile.TemporaryDirectory() as td:
        stem = Path(td) / "test4"
        stem.with_suffix(".cpp").write_text(libcode)
        so = stem.with_suffix(".so")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-fPIC",
                "-shared",
                "-I",
                str(here),
                str(stem.with_suffix(".cpp")),
                "-o",
                str(so),
            ],
            check=True,
        )
        lib = ct.CDLL(str(so))
        assert lib.load_lens(bytes(here / "grid.bin")) == 1
        lib.test4.argtypes = (ct.c_void_p, ct.c_int, ct.c_void_p)
        lib.test4.restype = None

    def evaluate(args):
        args = np.ascontiguousarray(args, dtype=float)
        assert args.ndim == 2 and args.shape[1] == 5
        res = np.empty((len(args), 2))
        lib.test4(args.ctypes.data, len(args), res.ctypes.data)
        return res

    return evaluate


# Numerical angular integral. The endpoint transformation avoids the square root
# at the source limb, with the two image radii and masks evaluated independently.
phi, weights = np.polynomial.legendre.leggauss(40)
weights = 0.5 * (1 - phi) * weights
phi = 1 - (0.5 - 0.5 * phi) ** 2


def direct(d, re, rr, u, v):
    k = rr / re

    def ray(x):
        r = re * x
        if d + r <= 1:
            theta = np.pi
        elif abs(d - r) >= 1:
            return 0
        else:
            theta = np.arccos(np.clip((d * d + r * r - 1) / (2 * d * r), -1, 1))
        mu = np.sqrt(np.maximum(0, 1 - d * d - r * r + 2 * d * r * np.cos(theta * phi)))
        brightness = weights @ (1 - u * (1 - mu) - v * (1 - mu) ** 2) * theta / np.pi
        y = np.sqrt(x * x + 4)
        area = (x * x + 2) / y
        plus = 0.5 * (area + x) if (y + x) > 2 * k else 0
        minus = 0.5 * (area - x) if (y - x) > 2 * k else 0
        return (plus + minus - x) * brightness

    points = [abs(1 - d) / re, 1, 3, 10, 30, 100]
    if k > 0:
        points.append(abs(1 / k - k))
    value = quad(
        ray, 0, (1 + d) / re, points=points, epsabs=1.0e-10, epsrel=1.0e-9, limit=200
    )[0]
    return 2 * re * re * value / (1 - u / 3 - v / 6)


def occ(d, rr):
    # Integrate WD vertical strips, avoiding two-circle formulas.
    if d <= 1 - rr:
        return 1.0
    if d >= 1 + rr:
        return 0.0

    def f(x):
        return np.sqrt(max(0, min(1 - x * x, (1 - (d + rr * x) ** 2) / rr**2)))

    return (
        2
        / np.pi
        * quad(
            f,
            -1,
            1,
            points=[(1 - d) / rr, (1 - rr * rr - d * d) / (2 * d * rr)],
            epsabs=1.0e-11,
            epsrel=1.0e-10,
        )[0]
    )


def tests():
    fast = fast_kernel()
    rng = np.random.default_rng(63082902)
    n = 256
    d = np.r_[np.linspace(0, 1.5, 9), [0.39] * 4, rng.uniform(0.9, 1.1, n - 13)]
    re = rng.uniform(0.019, 0.035, n)
    rr = rng.uniform(0.003, 0.042, n)
    u = rng.uniform(0.32, 0.78, n)
    v = rng.uniform(-0.1, 0.25, n)
    co = np.column_stack((d, re, rr, u, v))
    co[:13, 1:] = [0.024, 0.0217, 0.6, 0.0]
    co[9:13, 2] = [0.022, 0.013, 0.024, 0.0]
    a = fast(co)
    pred = np.array([(direct(*r), occ(r[0], r[2])) for r in co])
    err = np.abs(a - pred) * 1.0e6
    print("Median and worst absolute errors (ppm of each source)")
    print(np.median(err, axis=0), err.max(axis=0))
    pos = err[:, 0].argmax()
    print("Worst", co[pos], a[pos], pred[pos])
    print("d re rr u v    pulse_ppm    direct_ppm    eclipse")
    print(np.column_stack((co, a[:, 0] * 1e6, pred[:, 0] * 1e6, a[:, 1]))[:13])
    # Uniform source, concentric disks have exact analytic image areas.
    r = np.linspace(0.01, 0.05, 200)
    k = np.linspace(0.0, 2.95, 200)
    rr = k * r
    z = np.zeros_like(k)
    y = 0.5 * (np.sqrt(1 + 4 * r * r) + 1)
    exact = y * y - np.maximum(y - 1, rr) ** 2 - 1
    ana = fast(np.column_stack((z, r, rr, z, z)))[:, 0]
    print("Uniform disk analytic max error [ppm]", 1e6 * np.max(np.abs(ana - exact)))
    v = np.repeat(co, 2000, axis=0)
    start = perf_counter()
    fast(v)
    print(
        "Evaluation microseconds per point", (perf_counter() - start) / len(v) * 1.0e6
    )
    assert err[:, 0].max() < 1.0
    assert err[:, 1].max() < 1.0e-3
    assert np.max(np.abs(ana - exact)) < 1.0e-6
    np.savetxt(
        here / "checks.csv",
        np.column_stack([co, 1e6 * a[:, 0], 1e6 * pred[:, 0], a[:, 1], pred[:, 1]]),
        delimiter=",",
        fmt="%.14g",
        comments="",
        header="d,re,rr,u,v,fast_ppm,direct_ppm,back_covered,back_direct",
    )
    correction(fast)


def correction(fast):
    import pandas as pd

    a = pd.read_csv(here / "../../results/posterior_A4.csv.gz")
    rr = a.R2 / a.R1
    mu = np.sqrt(1 - a.b**2)
    # Invert the old local-source amplitude for the exact matching scale.
    re = np.sqrt(
        (a.peak_phys * 1.0e-6 * (1 - a.u / 3) / (1 - a.u + a.u * mu) + rr**2) / 2
    )
    z = np.zeros(len(a))
    p = fast(np.column_stack((a.b, re, rr, a.u, z)))[:, 0] * 1.0e6
    s = fast(np.column_stack((a.b, re, z, a.u, z)))[:, 0] * 1.0e6
    old = a.peak_phys.to_numpy()
    rows = []
    for key, y in [
        ("re_over_R1", re),
        ("local_ppm", old),
        ("full_ppm", p),
        ("full_minus_local_ppm", p - old),
        ("lens_only_ppm", s),
        ("blocking_ppm", s - p),
    ]:
        rows.append([key, *np.percentile(y, [2.5, 16, 50, 84, 97.5])])
    table = pd.DataFrame(rows, columns=["metric", "p025", "p16", "p50", "p84", "p975"])
    table.to_csv(here / "legacy_A4.csv", index=False, float_format="%.10g")
    print(table)


if __name__ == "__main__":
    tests()
