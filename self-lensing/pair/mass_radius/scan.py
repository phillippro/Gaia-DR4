"""Conditional lens-strength and occulting-radius scans. Not a second dynamical mass."""

import ctypes as C, os, tempfile, subprocess
import numpy as np, pandas as pd
from scipy.special import logsumexp
from scipy.integrate import cumulative_trapezoid
from joint import here, out, System, names


def run():
    j = System("forecast")
    df = pd.read_csv(out / "forecast.csv.gz").iloc[::2].reset_index(drop=True)
    x = np.ascontiguousarray(
        df[names[:12] + ["beta_G", "u", "v", "depth_occ", "plx", "contrast"]].values,
        float,
    )
    x[:, 15] *= 1e-6
    with tempfile.TemporaryDirectory() as temp:
        path = temp + "/scan.so"
        subprocess.run(
            [
                os.getenv("CXX", "g++"),
                "-std=c++17",
                "-fPIC",
                "-O3",
                "-shared",
                str(here / "scan.cpp"),
                "-o",
                path,
            ],
            check=True,
        )
        lib = C.CDLL(path)
        assert lib.load_lens(os.fsencode(here / "lens/grid.bin")) == 1
        fn = lib.scan
        fn.argtypes = [
            C.c_int,
            C.c_void_p,
            C.c_void_p,
            C.c_int,
            C.c_int,
            C.c_void_p,
            C.c_void_p,
        ]
        fn.restype = None
        rows = []
        for label, mode, grid in [
            ("M_lens", 1, np.linspace(0.4, 2.7, 93)),
            ("R_block", 2, np.linspace(0, 2.4, 97)),
        ]:
            ll = np.zeros((len(x), len(grid)))
            fn(
                len(x),
                x.ctypes.data,
                j.dyn.tess.ctypes.data,
                mode,
                len(grid),
                grid.ctypes.data,
                ll.ctypes.data,
            )
            assert np.isfinite(ll).all(), label
            y = logsumexp(ll, axis=0) - np.log(len(x))
            eff = np.exp(2 * logsumexp(ll, axis=0) - logsumexp(2 * ll, axis=0))
            curve = np.exp(y - y.max())
            cdf = cumulative_trapezoid(curve, grid, initial=0)
            cdf /= cdf[-1]
            prob = np.interp([0.025, 0.16, 0.50, 0.84, 0.95, 0.975], cdf, grid)
            pd.DataFrame(
                dict(value=grid, ln_mean_like=y, relative_like=curve, ess=eff, cdf=cdf)
            ).to_csv(out / (label + ".csv"), index=False)
            trial = 1.07 if mode == 1 else 1.54
            rows.append(
                dict(
                    name=label,
                    n=len(x),
                    mode=grid[np.argmax(y)],
                    p025=prob[0],
                    p16=prob[1],
                    p50=prob[2],
                    p84=prob[3],
                    p95=prob[4],
                    p975=prob[5],
                    reference=trial,
                    rel_at_reference=np.interp(trial, grid, curve),
                    eff_at_mode=eff[np.argmax(y)],
                )
            )
            print(rows[-1], flush=True)
        pd.DataFrame(rows).to_csv(out / "lens_only.csv", index=False)


if __name__ == "__main__":
    run()
