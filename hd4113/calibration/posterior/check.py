"""Independent dense, CCD-level Gaussian likelihood for comparison with the compiled evaluator."""
import numpy as np
from scipy.integrate import solve_ivp
from model import Model, data, seed, DIR, GM, MASS_RATIO
from joint import Orbit, sky, mass


def predict(model, p):
    rows = model.rows
    d = model.d
    types = rows[:, 1]
    rv = types == 0
    gaia = types == 1
    hip = types == 2
    img = types == 3
    times = rows[img, 0]
    t = np.r_[rows[rv, 0], d.jd_tdb, rows[hip, 0], times]
    b = Orbit(p[0], p[1] + 2451145, p[2], np.rad2deg(p[3]), p[4])
    inc = np.rad2deg(np.arccos(p[5]))
    mb = mass(b, inc, p[14])
    mc = p[13] / MASS_RATIO
    mt = p[14] + mb + mc
    phase = b.coordinates(t)
    inner = sky(phase * b.scale(1.0), inc, np.rad2deg(p[6]))
    z0 = p[7] * np.exp(1j * p[8])
    zd = (p[10] + 1j * p[11]) * np.exp(1j * p[8])
    state = [z0.real, z0.imag, p[9], zd.real, zd.imag, p[12]]

    def f(_, x):
        return np.r_[x[3:], -GM * mt * x[:3] / np.linalg.norm(x[:3]) ** 3]

    years = (t - model.state_jd) / 365.25
    result = np.empty((6, len(years)))
    for mask, end in [(years < 0, years.min()), (years >= 0, years.max())]:
        if not mask.any():
            continue
        if end == 0:
            result[:, mask] = np.array(state)[:, None]
            continue
        sol = solve_ivp(
            f, (0, end), state, method="DOP853", dense_output=True, rtol=2e-13, atol=2e-14
        )
        assert sol.success
        result[:, mask] = sol.sol(years[mask])
    rel = result[0] + 1j * result[1]
    motion = inner - mc / mt * rel
    y = rows[:, 2].copy()
    X = rows[:, 5:].copy()
    n = rv.sum()
    y[rv] -= b.rv(t[:n]) - mc / mt * result[5, :n] * 4740.470463533348
    cc = motion[n : n + len(d.jd_tdb)]
    X[gaia, 4] += d.weights @ (cc.real * d.cos_pa + cc.imag * d.sin_pa)
    h = motion[n + len(cc) : -len(times)]
    X[hip, 4] += X[hip, 1] * h.real + X[hip, 0] * h.imag
    relative = (rel - inner)[-len(times) :]
    X[img, 4] = X[img, 0] * relative.imag + X[img, 1] * relative.real
    X[img, :2] = 0.0
    j = rows[rv, 4].astype(int)
    weights = 1 / (rows[rv, 3] ** 2 + p[15 + j] ** 2)
    A = np.eye(7)[j]
    W = A.T @ (weights[:, None] * A)
    offsets = np.linalg.solve(W, A.T @ (y[rv] * weights))
    rvchi = np.sum((y[rv] - A @ offsets) ** 2 * weights)
    det = np.linalg.slogdet(W)[1] - np.log(weights).sum()
    cov = np.diag(rows[:, 3] ** 2)
    cov[np.ix_(gaia, gaia)] = d.covariance(p[23], model.shared)
    cov[hip, hip] += p[22] ** 2
    L = np.linalg.cholesky(cov[~rv][:, ~rv])
    a = np.vstack([np.linalg.solve(L, X[~rv]), np.c_[np.zeros((5, 6)), np.diag(1 / model.sd)]])
    rhs = np.r_[np.linalg.solve(L, y[~rv]), np.zeros(5)]
    beta = np.linalg.lstsq(a, rhs, rcond=None)[0]
    e = rhs - a @ beta
    chi = e @ e
    det += np.linalg.slogdet(a.T @ a)[1] + 2 * np.log(np.diag(L)).sum()
    residual = y - X @ beta
    return np.array([rvchi, chi, det]), offsets, beta, residual, np.linalg.inv(a.T @ a)


def run():
    arrays = data()
    cases = [seed()]
    for i in range(4):
        root = DIR / "shared" / f"chain{i}"
        runs = sorted(root.glob("[0-9]*.npz"))
        if runs:
            cases.extend(np.load(runs[-1])["p"][-1, :2])
    differences = []
    for shared in [True, False]:
        model = Model(arrays, shared=shared)
        for p in cases:
            stat, offset, beta, _, cov = predict(model, p)
            score, info = model(p, True)
            r = info[0]
            L = r[35:156].reshape(11, 11)
            pars = np.linalg.solve(L.T, r[24:35])
            np.testing.assert_allclose(offset, r[10:17], atol=1e-5)
            np.testing.assert_allclose(pars, beta, atol=1e-5)
            np.testing.assert_allclose(np.linalg.inv(L @ L.T), cov, atol=1e-7)
            np.testing.assert_allclose(r[6:9], stat, rtol=0, atol=1e-4)
            differences.append(np.abs(stat - r[6:9]))
    print(
        "Comparisons",
        len(differences),
        "max |delta| in RV chi2, astrometric chi2, log determinant",
        np.max(differences, axis=0),
    )


if __name__ == "__main__":
    run()
