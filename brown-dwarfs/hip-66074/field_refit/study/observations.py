"""Check the data split, the Gaussian coordinate transform and external position densities."""
import copy, math, types
import numpy as np
from scipy.linalg import solve_triangular
from unittest.mock import patch
from core import CASES, CONSTANT, FILTERS, KEYS, ROOT, read, setup
from model import Model
import measurements

FIELDS = {"PS1_positions", "PS1_tied_dates", "stamp_plates", "external_sky"}


def pair(model, early):
    other = Model("g", model.threads, sky="gpGrid", early_b=early)
    align(model, other, early)
    return other


def align(m, other, early):
    n = m.n
    assert n == m.d["gaian"] == other.d["gaian"] == (138 if early else 165)
    assert m.k == other.k == 16 and m.nr == other.nr == 136 and other.n == n + 56
    assert np.all(m.d["rv"][:, 0] == 0)
    assert m.d["tags"].count("Gaia_A") == 86 and m.d["tags"].count("Gaia_B") == n - 86
    for k in ("observations", "observer", "H", "base", "tags", "ids"):
        np.testing.assert_array_equal(m.d[k], other.d[k][:n])
    for k in ("rv", "rotation", "ref", "rvkeys", "b0", "gaia_pairs"):
        np.testing.assert_array_equal(m.d[k], other.d[k])
    assert np.all(other.d["observations"][n:, 0] == 3) and np.all(other.d["observations"][n:, 5] == 0)
    for c, v in zip(m.d["covariance"], other.d["covariance"]):
        np.testing.assert_array_equal(c, v[:n, :n])
        assert not v[:n, n:].any() and not v[n:, :n].any()
        np.testing.assert_array_equal(v[n:, n:], other.d["covariance"][0][n:, n:])


def calendar(full):
    # Retain times and projections. Strip field values and all likelihood matrices.
    d = {k: full.d[k].copy() for k in ("rotation", "observations", "observer", "rv")}
    d["observations"][:, -1] = 0.0
    d["rv"][:, 3:] = 0.0
    return types.SimpleNamespace(n=full.n, nr=full.nr, threads=full.threads, s=full.s, d=d)


def match(early, complete):
    lookup = {(k, i): j for j, (k, i) in enumerate(zip(complete.d["tags"], complete.d["ids"]))}
    assert len(lookup) == complete.n
    ix = np.array([lookup[k, i] for k, i in zip(early.d["tags"], early.d["ids"])])
    extra = np.setdiff1d(np.arange(complete.n), ix)
    assert len(np.unique(ix)) == early.n and len(extra) == complete.n - early.n
    for k in ("observations", "observer", "H"):
        np.testing.assert_array_equal(early.d[k], complete.d[k][ix])
    np.testing.assert_array_equal(early.d["rv"], complete.d["rv"])
    assert np.all(complete.d["observations"][extra, 0] == 1) and np.all(
        complete.d["observations"][extra, 1] >= 1.0
    )
    return ix, extra


def schedule(full):
    complete = Model("g", full.threads, sky="gpGrid") if full.d["early_b"] else full
    use, held = match(full, complete)
    assert len(held) == (27 if full.d["early_b"] else 0)
    assert complete.n == 221 and np.array_equal(use[-56:], np.arange(165, 221))
    return complete, np.r_[use, complete.n + np.arange(complete.nr)], held


def reconstruction(m):
    X = m.d["H"]
    n = m.n
    out = []
    for i, (c, row) in enumerate(zip(m.d["covariance"], m.d["matrices"])):
        assert row.shape == (1 + 11 * n + 121 + n * n,)
        WX = np.linalg.solve(c, X)
        gram = X.T @ WX
        M = np.linalg.solve(gram, WX.T)
        L = np.linalg.cholesky(np.linalg.inv(gram))
        W = row[1 + 11 * n + 121 :].reshape(n, n)
        sign, det = np.linalg.slogdet(c)
        ld = np.log(np.diag(L)).sum() - 0.5 * det
        assert sign == 1.0
        errors = (
            abs(row[0] - ld),
            np.abs(M - row[1 : 1 + 11 * n].reshape(11, n)).max(),
            np.abs(L - row[1 + 11 * n : 1 + 11 * n + 121].reshape(11, 11)).max(),
            np.abs(W @ c @ W.T - np.eye(n)).max(),
        )
        assert max(errors) < 2.0e-8, errors
        out.append(
            dict(
                cell=i, logabs=errors[0], map_abs=errors[1], factor_abs=errors[2], white_abs=errors[3]
            )
        )
    return out


def isolation():
    from priors import Posterior

    guarded = measurements.read
    seen = set()

    def no_fields(k):
        if k in FIELDS:
            raise RuntimeError("Field measurements accessed in a withheld fit")
        seen.add(k)
        return guarded(k)

    results = {}
    with patch.object(measurements, "read", no_fields):
        for key in KEYS:
            obj = Posterior(**setup(key), threads=1)
            v = obj.log(np.random.default_rng(87236).uniform(size=(256, obj.ndim)))
            assert np.isfinite(v).all() and np.any(v > -1.0e80)
            results.setdefault(key[1], obj.mod)
        try:
            Model("g", 1, sky="gpGrid")
        except RuntimeError as e:
            assert str(e).startswith("Field measurements accessed")
        else:
            raise AssertionError("Negative control accepted a field model")
    assert seen == {"geometry", "transits", "velocities"}, seen
    x, y = results["training"], results["full"]
    assert x.d["rvkeys"] == y.d["rvkeys"]
    lookup = {(a, b): i for i, (a, b) in enumerate(zip(y.d["tags"], y.d["ids"]))}
    assert len(lookup) == 165
    ix = np.array([lookup[a, b] for a, b in zip(x.d["tags"], x.d["ids"])])
    assert len(np.unique(ix)) == 138
    np.testing.assert_array_equal(x.d["observations"], y.d["observations"][ix])
    np.testing.assert_array_equal(x.d["rv"], y.d["rv"])
    held = y.d["observations"][np.setdiff1d(np.arange(165), ix)]
    assert (held[:, 0] == 1).all() and (held[:, 1] >= 1).all()
    assert (x.d["observations"][x.d["observations"][:, 0] == 1, 1] < 1).all()
    for c, v in zip(x.d["covariance"], y.d["covariance"]):
        np.testing.assert_array_equal(c, v[np.ix_(ix, ix)])
    for phase, m in results.items():
        other = pair(m, phase == "training")
        season = Model("g", 1, sky="season")
        np.testing.assert_array_equal(season.d["covariance"][0][-56:, -56:], field_geometry(other)[2])
        for rec in reconstruction(m):
            yield dict(phase=phase, gaia_A=86, gaia_B=m.n - 86, rv_A=136, field=0, **rec)


def jac(m, p):
    start = 1 + 11 * m.n
    L = m.d["matrices"][:, start : start + 121].reshape(m.k, 11, 11)
    vals = np.log(np.diagonal(L, axis1=1, axis2=2)).sum(axis=1)
    return vals[p[:, 27].astype(int)]


def field_geometry(m):
    n = m.d["gaian"]
    t = np.array(m.d["tags"][n:])
    np.testing.assert_array_equal(t, np.repeat(("PS1", "Euclid", "CFHT"), [50, 2, 4]))
    assert m.n == n + 56
    cov = m.d["covariance"][0][n:, n:]
    assert not cov[t[:, None] != t[None, :]].any()
    times = np.array([float(r["mjd"]) for r in read(ROOT / "data/PS1_positions.csv")])
    year = np.floor((times - 55197.0) / 365.25)
    alt = cov.copy()
    alt[:50, :50] += 20.0 ** 2 * np.kron(np.equal.outer(year, year), np.eye(2))
    return t, cov, alt


def density(m, field, err=None):
    """Normalized joint log likelihood for each retained subset, with a bound in log space."""
    t, cov, alt = field_geometry(m)
    y = m.d["observations"][-56:, -1] - field
    assert y.shape == (len(field), 56)
    val = np.zeros((len(y), len(CASES)))
    bound = np.zeros_like(val)
    for j, case in enumerate(CASES):
        keep = ~np.isin(t, FILTERS.get(case, ()))
        if not keep.any():
            continue
        V = (alt if case == "seasonal" else cov)[np.ix_(keep, keep)]
        a = y[:, keep]
        L = np.linalg.cholesky(V)
        z = solve_triangular(L, a.T, lower=True)
        val[:, j] = (
            -0.5 * np.sum(z * z, axis=0)
            - np.log(L.diagonal()).sum()
            - 0.5 * len(L) * math.log(2.0 * math.pi)
        )
        if err is not None:
            # Direct minus conic absolute coordinate error <= err, individually.
            Q = np.linalg.inv(V)
            bound[:, j] = err * np.abs(a @ Q).sum(axis=1) + 0.5 * err ** 2 * np.abs(Q).sum() + 1.0e-9
    assert np.isfinite(val).all() and np.isfinite(bound).all()
    np.testing.assert_allclose(val[:, 2] + val[:, 3], val[:, 0], rtol=0.0, atol=3.0e-9)
    np.testing.assert_allclose(val[:, 4] + val[:, 5] - val[:, 3], val[:, 0], rtol=0.0, atol=3.0e-9)
    return val, bound


def split_prediction(m, full, y):
    return np.c_[y[:, : m.n], y[:, full.n :]], y[:, m.n : full.n]


def ratio_test(m, full, p, b, y):
    """The 11D map has a different determinant at each endpoint. Remove it at fixed b."""
    pred, field = split_prediction(m, full, y)
    delta = (full.run(p, b, mode=3, over=y) - jac(full, p)) - (
        m.run(p, b, mode=3, over=pred) - jac(m, p)
    )
    dif = np.abs(delta - CONSTANT - density(full, field)[0][:, 0])
    assert dif.max() < 2.0e-7, dif.max()
    return dif.max()
