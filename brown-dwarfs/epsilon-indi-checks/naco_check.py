"""Independent fit to the 32 published NACO epochs and season prediction check.

Run python3 naco_check.py [path/to/companion-data]. This fit does not call the
project's orbit or covariance routines. Only positions in the published table
and archive time matching in the existing project enter the comparison.
"""
import csv
import os
import sys
from pathlib import Path

for name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2, multivariate_t, multivariate_normal

ROOT = Path(__file__).resolve().parent
DATA = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else ROOT.parent / "companion-data"
)
with (DATA / "results/indi_naco_log.csv").open() as f:
    positions = list(csv.DictReader(f))
assert len(positions) == 32


def arr(name):
    return np.array([float(r[name]) for r in positions])


sep = arr("sep_mas")
pa = np.deg2rad(arr("pa_deg"))
err = np.c_[arr("err_sep_mas"), np.deg2rad(arr("err_pa_deg")) * sep]
season = np.array([int(x["date"][:4]) for x in positions])
rad = np.c_[np.sin(pa), np.cos(pa)]
tan = np.c_[np.cos(pa), -np.sin(pa)]
rotation = np.stack([rad, tan], axis=1)
obs = np.c_[sep, np.zeros_like(sep)]
bounds = (
    [8.0, 0.15, 2008.0, -1200.0, -1200.0, -1200.0, -1200.0],
    [15.0, 0.88, 2012.0, 1200.0, 1200.0, 1200.0, 1200.0],
)


def orbit(t, par):
    per, e, t0 = par[:3]
    M = (t - t0) * 2 * np.pi / per
    E = M.copy()
    for _ in range(18):
        E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    assert np.max(abs(E - e * np.sin(E) - M)) < 1.0e-10
    return np.c_[np.cos(E) - e, np.sin(E) * np.sqrt(1.0 - e * e)]


def residual(t, par):
    eastnorth = orbit(t, par) @ par[3:].reshape(2, 2)
    return ((obs - np.einsum("nij,nj->ni", rotation, eastnorth)) / err).ravel()


def fit(t, keep):
    idx = np.repeat(keep, 2)
    init = np.array([11.0, 0.54, 2010.15])
    mat = np.linalg.lstsq(orbit(t[keep], init), sep[keep, None] * rad[keep], rcond=None)[0]
    f = least_squares(
        lambda x: residual(t, x)[idx],
        np.r_[init, mat.ravel()],
        bounds=bounds,
        x_scale="jac",
        ftol=1.0e-12,
        xtol=1.0e-11,
        gtol=1.0e-10,
        jac="3-point",
        diff_step=3.0e-8,
        max_nfev=300,
    )
    assert f.success and not np.any(f.active_mask) and np.linalg.matrix_rank(f.jac) == 7
    return f


def fit_polar(t, reference):
    """Model separation and the wrapped position angle directly."""

    def polar(par):
        xy = orbit(t, par) @ par[3:].reshape(2, 2)
        d = np.linalg.norm(xy, axis=1)
        a = np.arctan2(xy[:, 0], xy[:, 1])
        da = (a - pa + np.pi) % (2 * np.pi) - np.pi
        return (np.c_[sep - d, sep * da] / err).ravel()

    result = least_squares(
        polar,
        reference,
        bounds=bounds,
        x_scale="jac",
        ftol=1.0e-11,
        jac="3-point",
        diff_step=3.0e-8,
    )
    assert result.success and not np.any(result.active_mask)
    return result


def polar_uncertainties(f):
    """Local formal errors at quoted measurement scale. No chi2 rescaling."""
    cov = np.linalg.inv(f.jac.T @ f.jac)
    u, sing, vt = np.linalg.svd(f.x[3:].reshape(2, 2))
    # The major axis is a simple singular value, its gradient is u_1 v_1^T.
    assert sing[0] > 2 * sing[1]
    da = np.r_[np.zeros(3), np.outer(u[:, 0], vt[0]).ravel()]
    step = 1.0e-4
    raw = f.x[3:].reshape(2, 2)
    numeric = np.array(
        [
            (np.linalg.norm(raw + g, 2) - np.linalg.norm(raw - g, 2)) / (2 * step)
            for g in (step * np.eye(4)).reshape(-1, 2, 2)
        ]
    )
    np.testing.assert_allclose(da[3:], numeric, atol=1.0e-7)
    sepchi, pachi = np.sum(f.fun.reshape(-1, 2) ** 2, axis=0)
    return dict(
        polar_sigma_period_yr=np.sqrt(cov[0, 0]),
        polar_sigma_a_mas=np.sqrt(da @ cov @ da),
        polar_sigma_e=np.sqrt(cov[1, 1]),
        polar_chi2_separation=sepchi,
        polar_chi2_pa=pachi,
    )


def correlated_fold(t, yr, start):
    """Predict a complete, excluded season with its own shared plate offsets."""
    train = np.repeat(season != yr, 2)
    test = ~train
    offsets = []
    for y in sorted(set(season)):
        scale = (season == y) * sep
        zeros = np.zeros(len(scale))
        offsets.append((np.c_[0.001 * scale, zeros] / err).ravel())
        offsets.append((np.c_[zeros, np.deg2rad(0.05) * scale] / err).ravel())
    J = np.column_stack(offsets)
    C = np.eye(len(J)) + J @ J.T
    assert np.max(abs(C[train][:, test])) == 0
    R = np.linalg.inv(np.linalg.cholesky(C[train][:, train]))
    f = least_squares(
        lambda x: R @ residual(t, x)[train],
        start,
        bounds=bounds,
        jac="3-point",
        diff_step=3.0e-8,
        x_scale="jac",
        ftol=1.0e-12,
    )
    assert f.success and not np.any(f.active_mask)
    H = deriv(t, f.x)
    np.testing.assert_allclose(R @ H[train], f.jac, atol=1.0e-4, rtol=1.0e-5)
    M = H[test] @ np.linalg.inv(np.linalg.qr(f.jac, mode="reduced")[1])
    pred = C[test][:, test] + M @ M.T
    d = residual(t, f.x)[test]
    return multivariate_normal.logpdf(d, cov=pred)


def deriv(t, x):
    col = []
    for j, h in enumerate([1.0e-5, 1.0e-6, 1.0e-5, 1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3]):
        v = np.eye(7)[j] * h
        col.append((residual(t, x + v) - residual(t, x - v)) / (2 * h))
    return np.stack(col, axis=1)


def fold(t, yr):
    keep = season != yr
    train = np.repeat(keep, 2)
    test = ~train
    f = fit(t, keep)
    dof = sum(train) - len(f.x)
    s2 = f.fun @ f.fun / dof
    d = residual(t, f.x)[test]
    J = deriv(t, f.x)
    np.testing.assert_allclose(J[train], f.jac, atol=1.0e-4, rtol=1.0e-5)
    M = J[test] @ np.linalg.inv(np.linalg.qr(J[train], mode="reduced")[1])
    C = np.eye(len(d)) + M @ M.T
    # With unknown overall residual scale, a local flat regression prior and
    # log-flat scale prior give a multivariate t predictive distribution.
    quoted = multivariate_normal.logpdf(d, cov=C)
    fitted = multivariate_t.logpdf(d, shape=s2 * C, df=dof)
    corr = correlated_fold(t, yr, f.x)
    return dict(
        omitted_year=yr,
        n_coordinates=len(d),
        train_scale=np.sqrt(s2),
        predictive_chi2=d @ np.linalg.solve(C, d),
        logscore_quoted=quoted,
        logscore_fitted=fitted,
        logscore_gain=fitted - quoted,
        logscore_season=corr,
        season_gain=corr - quoted,
    )


def save(rows, name):
    with (ROOT / name).open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def main():
    stats = []
    allrows = []
    for clock in ("printed_year", "mid_year", "first_year", "last_year", "weighted_year"):
        t = arr(clock)
        f = fit(t, np.ones(len(t), bool))
        val = f.fun @ f.fun
        nu = len(f.fun) - len(f.x)
        assert nu == 57
        a = np.linalg.norm(f.x[3:].reshape(2, 2), ord=2)
        summary = dict(
            clock=clock,
            period_years=f.x[0],
            ecc=f.x[1],
            a_mas=a,
            chi2=val,
            dof=nu,
            ratio=val / nu,
            gaussian_lower_tail=chi2.cdf(val, nu),
            rms_scale=np.sqrt(val / nu),
        )
        polar = fit_polar(t, f.x)
        summary.update(
            polar_period_yr=polar.x[0],
            polar_a_mas=np.linalg.norm(polar.x[3:].reshape(2, 2), 2),
            polar_e=polar.x[1],
            polar_ratio=polar.fun @ polar.fun / nu,
        )
        summary.update(polar_uncertainties(polar))
        assert abs(summary["polar_ratio"] - summary["ratio"]) < 0.002
        tests = [dict(clock=clock, **fold(t, y)) for y in sorted(set(season))]
        assert sum(r["n_coordinates"] for r in tests) == 64 and len(tests) == 10
        allrows.extend(tests)
        summary.update(
            n_folds=len(tests),
            n_prefer_fitted=sum(x["logscore_gain"] > 0 for x in tests),
            total_predictive_chi2=sum(x["predictive_chi2"] for x in tests),
            sum_logscore_gain=sum(x["logscore_gain"] for x in tests),
            n_prefer_season=sum(x["season_gain"] > 0 for x in tests),
            sum_season_gain=sum(x["season_gain"] for x in tests),
        )
        print(summary)
        stats.append(summary)
    save(stats, "naco_timing.csv")
    save(allrows, "naco_predictions.csv")


if __name__ == "__main__":
    main()
