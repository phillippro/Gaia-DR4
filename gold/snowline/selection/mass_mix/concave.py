"""Maximize a concave mixture likelihood. Certify the objective with its tangent plane."""
import ctypes
from dataclasses import dataclass
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
from scipy.optimize import minimize


def compile_solver(directory):
    cc = shutil.which("cc")
    if not cc or sys.platform not in ("linux", "darwin"):
        return None
    path = Path(directory) / "active.so"
    subprocess.run(
        [
            cc,
            "-std=c99",
            "-O3",
            "-fPIC",
            "-Wall",
            "-Wextra",
            "-dynamiclib" if sys.platform == "darwin" else "-shared",
            str(Path(__file__).with_name("active.c")),
            "-o",
            str(path),
            "-lm",
        ],
        check=True,
    )
    f = ctypes.CDLL(str(path.resolve())).active_max
    ptr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [ctypes.c_int, ctypes.c_int, ptr, ptr, ptr, ptr]
    f.restype = ctypes.c_int
    return f


@dataclass
class Fit:
    fractions: np.ndarray
    score: float
    gap: float
    evaluations: int


def matrix(basis, cells, twin_rule):
    """Rates in units of 10^-3 per eligible star. Last two columns are twin, empty."""
    if twin_rule not in ("free", "by_mass", "absent"):
        raise ValueError("Unknown twin treatment")
    n = len(basis)
    m = basis.shape[1] - 2 + int(twin_rule == "by_mass")
    g = np.asarray(cells) // 4
    b = np.zeros((n, 3 * m + int(twin_rule == "free")))
    a = basis[:, -1]
    j = g[:, None] * m + np.arange(m)[None, :]
    b[np.arange(n)[:, None], j] = basis[:, :m] - a[:, None]
    limits = np.repeat(np.eye(3), m, axis=1)
    if twin_rule == "free":
        b[:, -1] = basis[:, -2] - a
        limits = np.column_stack((limits, np.ones(3)))
    return a, b * 0.001, limits


def gap(x, g, common):
    # Every extreme point has either 100% shared twins or the best pure
    # component (including empty) separately in each mass bin.
    d = g[:-1] if common else g
    best = np.maximum(d.reshape(3, -1).max(axis=1), 0.0).sum()
    if common:
        best = max(best, g[-1])
    return max(0.0, 1000.0 * best - g @ x)


def expand(x, rule):
    m = x[:-1] if rule == "free" else x
    a = m.reshape(3, -1) * 0.001
    if rule != "by_mass":
        a = np.column_stack([a, np.full(3, x[-1] * 0.001 if rule == "free" else 0.0)])
    return np.column_stack([a, 1.0 - a.sum(1)])


def objective(x, a, b, w):
    y = a + b @ x
    if y.min() <= 0.0:
        return np.inf, np.zeros_like(x)
    return -w @ np.log(y), -(w / y) @ b


def polish(x, a, b, w, limits, common, goal):
    # Remove residual error in the interior of the estimated active face.
    for _ in range(12):
        old, neg = objective(x, a, b, w)
        if gap(x, -neg, common) < goal:
            break
        tight = (limits @ x) > 1000.0 - 1.0e-7
        free = x > 1.0e-12
        if not tight.any():
            free |= neg < -1.0e-11
        if not free.any():
            break
        for _ in range(len(x)):
            z = b[:, free] / (a + b @ x)[:, None]
            d = np.zeros_like(x)
            h = (z.T * w) @ z
            if tight.any():
                # Work within the boundary selected by the constrained fit.
                # The global gap check still considers all possible faces.
                A = limits[tight][:, free]
                kkt = np.block([[h, A.T], [A, np.zeros((len(A), len(A)))]])
                rhs = np.r_[-neg[free], 1000.0 - limits[tight] @ x]
                d[free] = np.linalg.lstsq(kkt, rhs, rcond=1.0e-12)[0][: len(h)]
            else:
                d[free] = np.linalg.lstsq(h, -neg[free], rcond=1.0e-12)[0]
            blocked = (x < 1.0e-12) & (d < 0.0)
            if not blocked.any():
                break
            free[blocked] = False
        if not neg @ d < 0.0:
            break
        step = 1.0
        if (d < 0.0).any():
            step = min(step, (-x[d < 0.0] / d[d < 0.0]).min())
        if step <= 0.0:
            break
        for _ in range(22):
            trial = np.maximum(0.0, x + step * d)
            worst = (limits @ trial).max()
            if 1000.0 < worst < 1000.0 + 1.0e-9:
                trial *= 1000.0 / worst
            if worst <= 1000.0 + 1.0e-9 and objective(trial, a, b, w)[0] <= old + 1.0e-10:
                x = trial
                break
            step *= 0.5
        else:
            break
    return x


def maximize(basis, cells, counts, twin_rule="free", goal=2.0e-5, solver=None):
    """Fit all amplitudes at fixed shape on training data. Return fractions including empty."""
    counts = np.asarray(counts, dtype=float)
    use = counts > 0.0
    a, b, limits = matrix(basis[use], cells[use], twin_rule)
    w = counts[use]
    if not np.isfinite(b).all() or (counts < 0.0).any():
        raise ValueError("Invalid observations")
    size = b.shape[1]
    common = twin_rule == "free"
    x0 = np.full(size, 5.0 / (size // 3))
    if common:
        x0[-1] = 0.7
    if solver is not None and common:
        x = x0.copy()
        n = solver(len(a), size, np.ascontiguousarray(a), np.ascontiguousarray(b), w, x)
        if n and (limits @ x).max() <= 1000.0 and x.min() >= 0.0:
            loss, neg = objective(x, a, b, w)
            err = gap(x, -neg, True)
            if np.isfinite(loss) and np.isfinite(neg).all() and err <= goal:
                return Fit(expand(x, twin_rule), -loss, err, n)
    total = 0
    err = np.inf
    neg = None
    for constrained in (False, True):
        if constrained:
            # A general feasible fallback also covers very high fractions.
            r = minimize(
                objective,
                x0,
                args=(a, b, w),
                method="SLSQP",
                jac=True,
                bounds=[(0.0, 1000.0)] * size,
                constraints=[
                    dict(type="ineq", fun=lambda x: 1000.0 - limits @ x, jac=lambda x: -limits)
                ],
                options=dict(ftol=1.0e-12, maxiter=500),
            )
        else:
            # Solve the relaxed nonnegative problem first. A solution feasible
            # for all three simplexes has the same global optimum.
            r = minimize(
                objective,
                x0,
                args=(a, b, w),
                method="L-BFGS-B",
                jac=True,
                bounds=[(0.0, 1000.0)] * size,
                options=dict(gtol=1.0e-10, ftol=2.0e-15, maxiter=400),
            )
        total += r.nfev
        x = np.maximum(r.x, 0.0)
        if (limits @ x).max() > 1000.0 + 1.0e-9:
            continue
        x *= min(1.0, 1000.0 / max((limits @ x).max(), 1.0))
        x = polish(x, a, b, w, limits, common, goal)
        loss, neg = objective(x, a, b, w)
        err = gap(x, -neg, common)
        if np.isfinite(loss) and np.isfinite(neg).all() and err <= goal:
            q = expand(x, twin_rule)
            if q.min() < -1.0e-10:
                raise ArithmeticError("Negative mixture fraction")
            return Fit(q, -loss, err, total)
    raise ArithmeticError("No optimum certified", str(r.message), err, x, neg)
