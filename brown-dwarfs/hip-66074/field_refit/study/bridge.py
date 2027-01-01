"""Balanced bridge estimates and mixture estimates with bounded errors in log density.

A and B refer to two posterior distributions here, not to two celestial objects.
A = omitted field, training, or U. B = original field, full, or S.
"""
from dataclasses import dataclass
import math
import numpy as np
from scipy.special import expit, log_expit, logsumexp
from scipy.optimize import brentq
from core import CASES, logmean, supported


@dataclass
class Run:
    seed: int
    logw: float
    w: np.ndarray
    parent: np.ndarray
    value: np.ndarray
    bound: np.ndarray

    def __post_init__(self):
        n = len(self.w)
        assert self.value.shape == self.bound.shape and len(self.value) == n
        assert self.value.ndim == 2 and self.value.shape[1] in (1, len(CASES))
        assert (
            np.isfinite(self.value).all()
            and np.isfinite(self.bound).all()
            and (self.bound >= 0.0).all()
        )
        assert np.isfinite(self.logw) and self.parent.shape == (n,) and self.parent.min() >= 0
        assert (self.w > 0).all() and abs(self.w.sum() - 1.0) < 1.0e-9

    @property
    def x(self):
        return self.value[:, 0]

    @property
    def epsilon(self):
        return self.bound[:, 0]


def pool(group):
    w = np.concatenate([r.w for r in group]) / len(group)
    x = np.concatenate([r.x for r in group])
    e = np.concatenate([r.epsilon for r in group])
    assert abs(w.sum() - 1.0) < 1.0e-9 and len(w) == len(x)
    return x, w, e


def root(a, b):
    """Solve the equal-posterior-weight bridge equation with a stable log fallback."""
    x, w = a
    y, v = b

    def equation(u):
        p = w @ expit(x - u)
        q = v @ expit(u - y)
        if min(p, q) > 1.0e-150:
            return math.log(p) - math.log(q)
        return logsumexp(log_expit(x - u), b=w) - logsumexp(log_expit(u - y), b=v)

    lo = min(x.min(), y.min()) - 1.0
    hi = max(x.max(), y.max()) + 1.0
    u = brentq(equation, lo, hi, xtol=2.0e-11)
    p = w @ expit(x - u)
    q = v @ expit(u - y)
    assert abs(p - q) < 2.0e-9 and abs(equation(u)) < 1.0e-7
    return u, p + q


def evaluate(A, B, constant=0.0, enclose=True):
    """Column 0 holds log(dB/dA) up to the unknown evidence factor."""
    x, w, e = pool(A)
    y, v, f = pool(B)
    za = logmean([a.logw for a in A])
    zb = logmean([b.logw for b in B])
    direct = zb - za - constant
    u, overlap = root((x, w), (y, v))
    if enclose and (e.any() or f.any()):
        lo = root((x - e, w), (y - f, v))[0] - 5.0e-10
        hi = root((x + e, w), (y + f, v))[0] + 5.0e-10
    else:
        lo = hi = u
    assert lo <= u <= hi
    return dict(
        za=za,
        zb=zb,
        direct=direct,
        bridge=u,
        lo=lo,
        hi=hi,
        difference=u - direct,
        overlap=overlap,
        forward=logsumexp(x, b=w),
        backward=-logsumexp(-y, b=v),
    )


def concentration(pieces):
    """Upper bound on each normalized parent share, including projection error."""
    weights = []
    parents = []
    offset = 0
    for r, lo, hi in pieces:
        assert np.all(hi >= lo - 1.0e-10)
        a = np.log(r.w)
        weights.append((a + lo, a + hi))
        parents.append(r.parent + offset)
        offset += r.parent.max() + 1
    lower = logsumexp(np.concatenate([a for a, b in weights]))
    up = np.exp(np.concatenate([b for a, b in weights]) - lower)
    q = np.bincount(np.concatenate(parents), weights=up)
    assert q.sum() >= 1.0 - 1.0e-7
    return 1.0 / (q @ q), q.max()


def bridge_checks(A, B, out):
    J = []
    for k, runs in enumerate((A, B)):
        for r in runs:
            # Relative weight of the other endpoint in the balancing mixture.
            low = r.x - r.epsilon - out["hi"]
            high = r.x + r.epsilon - out["lo"]
            if k:
                low, high = -high, -low
            J.append(concentration([(r, log_expit(low), log_expit(high))]))
    return dict(min_ess=min(a for a, b in J), max_peak=max(b for a, b in J))


def independent_checks(A, B):
    out = {}
    for prefix, group, s in (("forward", A, 1.0), ("backward", B, -1.0)):
        limits = []
        ln = []
        for r in group:
            lo = s * r.x - r.epsilon
            hi = s * r.x + r.epsilon
            limits.append(concentration([(r, lo, hi)]))
            ln.append((logsumexp(lo, b=r.w), logsumexp(hi, b=r.w)))
        m = min(a for a, b in limits)
        q = max(b for a, b in limits)
        width = max(b for a, b in ln) - min(a for a, b in ln)
        for label, val in dict(ess=m, peak=q, span=width, support=supported(m, q, width)).items():
            out[prefix + "_" + label] = val
    return out


def mixture(A, B, out, paired=False, enclose=True):
    """log Z_m/Z_A for each field choice m. At the root the denominator is exactly 1:
    E_A[sigmoid(u-x)] + E_B[sigmoid(u-y)] = 1, with weight 1 per endpoint.
    """
    u = out["bridge"]
    lhs = out["lo"]
    rhs = out["hi"]
    assert all(r.value.shape[1] == len(CASES) for r in A + B)
    if paired:
        assert len(A) == len(B) == 1
    sums = []
    checks = [[] for _ in CASES]
    for group in (A, B):
        for r in group:
            den = log_expit(u - r.x)[:, None]
            h = r.value + den
            lw = (np.log(r.w) - math.log(len(group)))[:, None]
            if enclose:
                lo = r.value - r.bound + log_expit(lhs - r.x - r.epsilon)[:, None]
                hi = r.value + r.bound + log_expit(rhs - r.x + r.epsilon)[:, None]
            else:
                lo = hi = h
            if paired:
                for j in range(len(CASES)):
                    checks[j].append((r, lo[:, j], hi[:, j]))
            sums.append(np.stack([logsumexp(lw + a, axis=0) for a in (h, lo, hi)]))
    z = logsumexp(np.stack(sums), axis=0)
    assert abs(z[0, 0] - u) < 1.0e-7 and abs(z[0, -1]) < 1.0e-7
    # Use the tighter identity at either control endpoint.
    z[:, 0] = [u, lhs, rhs]
    z[:, -1] = 0.0
    result = {}
    for j, case in enumerate(CASES):
        score, lo, hi = z[:, j]
        assert lo <= score + 1.0e-9 and hi >= score - 1.0e-9
        val = dict(
            ratio=score,
            lower=lo,
            upper=hi,
            change=score - u,
            change_lo=lo - rhs if j else 0.0,
            change_hi=hi - lhs if j else 0.0,
        )
        if paired:
            m, q = concentration(checks[j])
            val.update(min_ess=m, max_peak=q)
        result[case] = val
    return result


def jackknife(groups):
    """Joint deletion of each run. Each independent stratum contributes its own variance."""
    assert groups and all(len(x) >= 2 for x in groups)
    return math.sqrt(math.fsum((len(a) - 1) * float(np.var(a)) for a in groups))


def deletion(A, B, constant=0.0, field=False):
    for k, group in enumerate((A, B)):
        for run in group:
            a = [r for r in A if r.seed != run.seed]
            b = [r for r in B if r.seed != run.seed]
            assert len(a) + len(b) == len(A) + len(B) - 1
            z = evaluate(a, b, constant, enclose=False)
            vals = mixture(a, b, z, enclose=False) if field else {}
            yield k, run.seed, z, vals


def all_pairs(A, B, constant=0.0, field=False):
    for a in A:
        for b in B:
            v = evaluate([a], [b], constant)
            v.update(bridge_checks([a], [b], v))
            vals = mixture([a], [b], v, paired=True) if field else {}
            yield a.seed, b.seed, v, vals


def infer(A, B, constant=0.0, field=False):
    z = evaluate(A, B, constant)
    z.update(bridge_checks(A, B, z))
    z.update(independent_checks(A, B))
    deleted = list(deletion(A, B, constant, field))
    pair = list(all_pairs(A, B, constant, field))
    for col in ("direct", "bridge", "difference", "forward", "backward"):
        z[col + "_scale"] = jackknife(
            [[v[col] for i, seed, v, m in deleted if i == k] for k in (0, 1)]
        )
    z["span"] = max(v["hi"] for a, b, v, m in pair) - min(v["lo"] for a, b, v, m in pair)
    z["min_ess"] = min(z["min_ess"], min(v["min_ess"] for a, b, v, m in pair))
    z["max_peak"] = max(z["max_peak"], max(v["max_peak"] for a, b, v, m in pair))
    z["support"] = supported(z["min_ess"], z["max_peak"], z["span"])
    targets = {}
    if field:
        targets = mixture(A, B, z)
        for case, row in targets.items():
            pp = [m[case] for a, b, v, m in pair]
            n = min(r["min_ess"] for r in pp)
            peak = max(r["max_peak"] for r in pp)
            span = max(r["upper"] for r in pp) - min(r["lower"] for r in pp)
            back = max(r["change_hi"] for r in pp) - min(r["change_lo"] for r in pp)
            valid = supported(n, peak, max(span, back))
            row.update(
                min_ess=n,
                max_peak=peak,
                span=span,
                change_span=back,
                mix_support=valid,
                bridge_support=z["support"],
                support=valid * z["support"],
            )
            for col in ("ratio", "change"):
                row[col + "_scale"] = jackknife(
                    [[m[case][col] for i, s, v, m in deleted if i == k] for k in (0, 1)]
                )
    return z, targets, deleted, pair
