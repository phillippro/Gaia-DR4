"""Sensitivity to inner GR and conservative precession from a trial planetary bulge."""
import ctypes as ct
import json
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from secular import GM, MJ, OUT, BASE, NAMES, subset, take, sha
from fourth import fourth_parameters, fourth_lib
from statistics_report import archive, paired, report
from variants import draws

# Trial constants in the convention of equations 34-44 of Liu, Munoz & Lai (2015).
RADIUS_AU = 71492000.0 / 149597870700.0
K_TIDE = 0.25
K_SPIN = 0.125
RUNS = {
    "newtonian": (None, False),
    "slow": (240.0, False),
    "fast": (10.0, False),
    "fast_forward": (10.0, True),
}


@lru_cache(None)
def library():
    so = ct.CDLL(str(OUT / "bulges.so"))
    for name in ["batch", "field"]:
        func = getattr(so, name)
        ref = getattr(fourth_lib(), name)
        func.argtypes = ref.argtypes
        func.restype = ref.restype
    return so


def field(v):
    v = np.ascontiguousarray(v, dtype="d")
    assert v.shape == (20,)
    dy, grad = np.empty(12), np.empty(12)
    H = library().field(v.ctypes.data, dy.ctypes.data, grad.ctypes.data)
    return H, dy, grad


def parameters(d, spin_hours):
    states = fourth_parameters(d)
    if spin_hours is None:
        states[:, 13] = 0
        return np.pad(states, ((0, 0), (0, 2)))
    m0, m1, m2 = d["star"], d["m_b"] / MJ, d["m_C"] / MJ
    a, A = d["a_b"], d["a_C"]
    omega = 2 * np.pi * 365.25 * 24.0 / spin_hours
    common = (m0 + m1) * A ** 3 * RADIUS_AU ** 5 / (m1 * m2)
    return np.column_stack(
        (states, 15 * m0 * common * K_TIDE / a ** 8, common * K_SPIN * omega ** 2 / (GM * a ** 5))
    )


def integrate(states, years=-1.0e7, workers=2):
    p = np.ascontiguousarray(states, dtype="d")
    assert p.ndim == 2 and p.shape[1] == 20
    res = np.empty((len(p), len(NAMES) + 12))
    so = library()

    def run(i):
        n = min(len(p) - i, 24)
        status = so.batch(n, p[i:].ctypes.data, years, 0.03, 2.0e-11, res[i:].ctypes.data, 0, None)
        if status:
            raise ArithmeticError(status)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run, range(0, len(p), 24)))
    assert np.all(np.isfinite(res))
    return dict(**dict(zip(NAMES, res.T)), final=res[:, -12:])


def initial(full, idx, mode):
    d = take(full, idx)
    hours, forward = RUNS[mode]
    if forward:
        d["e_b"] = np.full(len(idx), 0.01)
    return parameters(d, hours), 1.0e7 if forward else -1.0e7


def validate(full, mode, replay=False):
    _, forward = RUNS[mode]
    refname = "cold4" if forward else "fourth"
    parent, _ = archive("global", refname)
    with np.load(OUT / f"bulge_{mode}.npz") as z:
        x = {k: z[k] for k in z.files}
    idx = x["idx"]
    assert np.array_equal(subset(full, len(idx)), idx)
    p, years = initial(full, idx, mode)
    if replay:
        pick = [0, len(idx) // 2, len(idx) - 1, np.argmin(x["emin"]), np.argmin(x["duration"])]
        replayed = integrate(p[pick], years)
        for k in ["duration", "emin", "emax", "final"]:
            np.testing.assert_allclose(x[k][pick], replayed[k], atol=2.0e-9, rtol=2.0e-9)
    meta = dict(years=years, mode=refname, qstop_au=0.03)
    data = report(take(full, idx), x, meta)
    data["paired"] = paired(parent, x, forward)
    return data


def main():
    full = draws("global")
    idx = subset(full, 3360)
    results = dict(
        radius_au=RADIUS_AU,
        k_tide=K_TIDE,
        k_spin=K_SPIN,
        spin_hours={k: v[0] for k, v in RUNS.items()},
        source=sha(BASE / "global/joint_draws.npz"),
        models={},
    )
    for mode in RUNS:
        path = OUT / f"bulge_{mode}.npz"
        if path.exists():
            raise FileExistsError(path)
        p, years = initial(full, idx, mode)
        value = integrate(p, years)
        np.savez_compressed(path, idx=idx, **value)
        r = validate(full, mode)
        print(mode, r["paired"]["event"], "stop", r["events"]["cutoff"]["fraction"], flush=True)
        results["models"][mode] = r
    (OUT / "precession.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
