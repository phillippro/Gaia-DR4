"""Evaluate the fully interacting hierarchy and recompute posterior weights."""
import numpy as np, ctypes as ct, time, argparse
from pathlib import Path
from measurements import P, O, save
from model import ptr, arr, OUT, Model, start
from posterior import Draws, getfile, paths, table
from sample import weights, quant, resample

lib = ct.CDLL(str(P / "tmp/newton.so"))
lib.trajectory.restype = None


def predict(mod, p, b, tol=1.0e-9):
    x = arr(np.atleast_2d(p))
    y = arr(np.atleast_2d(b))
    n = len(x)
    assert x.shape == (n, 30) and y.shape == (n, 11)
    d = mod.d
    out = np.empty((n, mod.n + mod.nr))
    err = np.empty((n, 4))
    a = [
        arr(z) for z in (d["rotation"], np.c_[d["observations"], d["observer"]], d["rv"], x, y, out, err)
    ]
    args = (n, min(mod.threads, n), int(mod.s == "c"), mod.n, mod.nr, ct.c_double(tol), *map(ptr, a))
    if getattr(mod, "diagnostic", 0):
        lib.trajectory_test.restype = None
        lib.trajectory_test(mod.diagnostic, *args)
    else:
        lib.trajectory(*args)
    if not (np.all(err[:, 0] >= 0.0) and np.all(np.isfinite(err)) and np.all(np.isfinite(out))):
        raise ValueError("Integration failed")
    return out, err


def proposal_predictions(mod, p, b):
    l, v, r = mod.run(p, b, mode=2, resid=True, aux=True)
    a = mod.d["observations"]
    k = a[:, 0].astype(int)
    c = a[:, 5] * np.take(b, [4, 9, 9, 9], axis=1)[:, k]
    return np.c_[a[:, -1] - c - r[:, : mod.n], r[:, 2 * mod.n :]]


def grid_deltas(mod, p, b, pred, observed):
    """Likelihood ratios at fixed physical coordinates for each noise
    component. The actual direct predictions are identical across cells.
    No proposal-coordinate density or Jacobian enters this calculation.
    """
    assert mod.s == "g" and mod.d["sky"] in ("gpGrid", "Acal") and mod.k == 16
    state = p.copy()
    grid = np.empty((len(p), mod.k))
    # Native scores include log|L| for mapping conditional Gaussian
    # coordinates to the 11 physical sky parameters. Direct/conic
    # differences use the same L, so it cancels there. At fixed physical
    # b it must be removed when switching between covariance cells.
    start = 1 + 11 * mod.n
    factors = mod.d["matrices"][:, start : start + 121].reshape(mod.k, 11, 11)
    logjac = np.log(np.diagonal(factors, axis1=1, axis2=2)).sum(axis=1)
    origin = logjac[p[:, 27].astype(int)]
    for i in range(mod.k):
        state[:, 27] = i
        grid[:, i] = mod.run(state, b, 3, over=pred) - observed + origin - logjac[i]
    assert np.isfinite(grid).all()
    np.testing.assert_allclose(grid[np.arange(len(p)), p[:, 27].astype(int)], 0.0, atol=1.0e-9)
    return grid


def run(d, size=0, tol=1.0e-9, check=False, chunk=256, control=False):
    t = time.monotonic()
    print(d.name, d.seed, "limit", size, "threads", d.threads, flush=True)
    idx = d.indices[d.w > 0.0]
    if size:
        idx = resample(np.random.default_rng(d.seed + 832), d.w, size)
    mod, p, r, w = d.get(idx)
    b = r[:, 47:58].copy()
    base = r[:, 0] - r[:, 5]
    ref = proposal_predictions(mod, p, b)
    np.testing.assert_allclose(mod.run(p, b, 2), base, atol=1.0e-8)
    np.testing.assert_allclose(mod.run(p, b, 3, over=ref), base, atol=1.0e-7)
    preds = []
    errs = []
    for i in range(0, len(p), chunk):
        y, e = predict(mod, p[i : i + chunk], b[i : i + chunk], tol)
        preds.append(y)
        errs.append(e)
        if not (i % chunk):
            print(" at", min(i + chunk, len(p)), len(p), round(time.monotonic() - t, 2), "s", flush=True)
    pred = np.vstack(preds)
    err = np.vstack(errs)
    l, v, _ = mod.run(p, b, 3, aux=True, over=pred)
    delta = l - base
    diff = abs(ref - pred)
    stat = np.c_[
        delta, diff[:, : mod.n].max(1), diff[:, mod.n :].max(1), v[:, 2] - r[:, 2], v[:, 3] - r[:, 3]
    ]
    print(
        "correction and differences",
        np.round(np.quantile(stat, [0.0, 0.05, 0.50, 0.95, 1.0], axis=0), 7),
        flush=True,
    )
    print("max errors", err.max(0), flush=True)
    print("importance ESS / N", weights(delta)[2] / len(p), "sec", time.monotonic() - t, flush=True)
    if check:
        j = np.unique(np.r_[np.argmax(abs(stat), axis=0), np.argmax(err, axis=0), 0, 1, 2])
        y, e = predict(mod, p[j], b[j], tol * 0.01)
        tll = mod.run(p[j], b[j], 3, over=y) - l[j]
        diff = abs(y - pred[j])
        print(
            "tight vs default",
            max(abs(tll)),
            diff[:, : mod.n].max(),
            diff[:, mod.n :].max(),
            e.max(0),
            flush=True,
        )
        assert max(abs(tll)) < 0.01
    if not size or control:
        f = d.controlfile if control else d.directfile
        # Keep every likelihood correction and selected prediction checks.
        # The deterministic forward model reproduces any other prediction.
        tmp = f.with_suffix(".partial.npz")
        take = np.unique(np.r_[0, np.argmax(abs(stat), axis=0), np.argmax(err, axis=0)])
        extra = {}
        if d.post.phaseA:
            ix_host = np.flatnonzero(mod.d["rv"][:, 1] == 1)
            assert mod.s == "c" and len(ix_host) == 12 - int(bool(mod.d["omit_host"]))
            extra["host_velocity"] = pred[:, mod.n + ix_host]
        if mod.s == "g" and mod.d["sky"] in ("gpGrid", "Acal"):
            extra["grid_delta"] = grid_deltas(mod, p, b, pred, l)
        np.savez_compressed(
            tmp, idx=idx, stat=stat, pred=pred[take], check_rows=take, error=err, tol=tol, **extra
        )
        tmp.replace(f)
        print(
            "normalization shift and ESS",
            (weights(delta) if control else d.weight(idx, stat))[::2],
            flush=True,
        )
    return stat, err


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("name", nargs="+")
    a.add_argument("--threads", type=int, default=3)
    a.add_argument("--size", type=int, default=0)
    a.add_argument("--seeds", type=str, default="")
    a.add_argument("--tol", type=float, default=1.0e-9)
    a.add_argument("--check", action="store_true")
    a.add_argument("--overwrite", action="store_true")
    a.add_argument(
        "--control",
        action="store_true",
        help="Save a finite systematic posterior redraw for secondary checks",
    )
    args = a.parse_args()
    if args.control:
        assert args.size >= 64
    if args.name == ["remaining"]:
        from experiments import plan

        args.name = [
            k
            for k in plan
            if k not in ("cd_pub",) and len(list((O / k).glob("posterior_*.npz"))) == len(plan[k])
        ]
    for name in args.name:
        for f in paths(name):
            d = Draws(f, args.threads)
            if args.seeds and str(d.seed) not in args.seeds.split(","):
                continue
            if not args.overwrite and (
                (args.control and (d.controlfile.exists() or d.directfile.exists()))
                or (not args.size and d.directfile.exists())
            ):
                continue
            run(d, args.size, args.tol, args.check, control=args.control)
