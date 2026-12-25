"""Test NACO chromatic refraction and PSF shifts on withheld nights.

Remove all corresponding published positions before forecasting the control
images. Use the full nominal image covariance for all reductions. Neither this
comparison nor its fitted colour factors select the adopted astrometry.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2

from indi_follow import indices, measure
from indi_primary import ACAT, Triple, geometry
from indi_timing import standard, timings
from inventory import read, save
from satellite import jacobian


def vectors(z, tag=""):
    return np.array([[float(r[tag + "east"]), float(r[tag + "north"])] for r in z])


def evaluate(key, days):
    n = len(days)
    log = read("results/indi_naco_log.csv")
    g, t = timings(log)
    dates = {r["date"] for r in days}
    drop = [float(r["mid_year"]) for r in log if r["date"] in dates]
    train = t[~t.year.isin(drop)].reset_index(drop=True)
    assert len(drop) == (0 if key == "extra" else n)
    second = (
        pd.concat([train, pd.DataFrame(measure(r) for r in days)], ignore_index=True)
        .sort_values("year")
        .reset_index(drop=True)
    )
    star = standard()
    tie = float(ACAT["parallax"]) * geometry()
    old = Triple(star, g, train, tie)
    new = Triple(star, g, second, tie)
    fit = old.fit()
    j = indices(new)
    assert np.allclose(new.year[j[:n]], [float(r["year"]) for r in days], rtol=0.0, atol=1.0e-8)
    H = jacobian(old, fit.p)
    J = jacobian(new, fit.p)[j]
    sig = new.sigma[j]
    C = (np.eye(2 * n) + J @ np.linalg.solve(H.T @ H, J.T)) * np.outer(sig, sig)
    pred = new.predict(fit.p)[j]
    nom = vectors(days)
    raw = vectors(days, "no_colour_")
    direct = np.column_stack([new.u[j], new.v[j]])

    def project(v):
        return np.sum(np.tile(v, (2, 1)) * direct, axis=1)

    def coords(x):
        return direct[:n] * x[:n, None] + direct[n:] * x[n:, None]

    np.testing.assert_allclose(project(nom), new.y[j], atol=1.0e-7)
    zero = project(raw) - pred
    correction = project(nom - raw)
    dist = coords(pred)
    orig = {r["date"]: r for r in log}
    detail = []
    for i, r in enumerate(days):
        q = dict(
            sample=key,
            date=r["date"],
            forecast_e=dist[i, 0],
            forecast_n=dist[i, 1],
            de=nom[i, 0] - dist[i, 0],
            dn=nom[i, 1] - dist[i, 1],
            colour_e=nom[i, 0] - raw[i, 0],
            colour_n=nom[i, 1] - raw[i, 1],
            nominal=np.linalg.norm(nom[i] - dist[i]),
            uncorrected=np.linalg.norm(raw[i] - dist[i]),
        )
        if r["date"] in orig:
            w = orig[r["date"]]
            a = np.deg2rad(float(w["pa_deg"]))
            vec = float(w["sep_mas"]) * np.array([np.sin(a), np.cos(a)])
            q["published"] = np.linalg.norm(vec - dist[i])
        detail.append(q)
    radius = np.linalg.norm(nom, axis=1)
    G = np.zeros((2 * n, 2))
    G[:n, 0] = radius * 0.001
    G[n:, 1] = radius * np.deg2rad(0.05)
    stats = []
    for label, cov in [("nominal", C), ("common plate", C + G @ G.T)]:
        W = np.linalg.inv(cov)
        slope = correction @ W @ correction
        optimum = -correction @ W @ zero / slope
        for method, err in [
            ("no colour", zero),
            ("nominal", zero + correction),
            ("fitted colour", zero + optimum * correction),
            ("Moffat", project(vectors(days, "core_")) - pred),
            ("DR4", project(vectors(days, "dr4_")) - pred),
        ]:
            dof = 2 * n - int(method == "fitted colour")
            score = err @ W @ err
            stats.append(
                dict(
                    sample=key,
                    covariance=label,
                    estimator=method,
                    n=n,
                    n_training=len(train),
                    colour_factor=optimum
                    if method == "fitted colour"
                    else (0.0 if method == "no colour" else 1.0),
                    factor_se=1.0 / np.sqrt(slope) if method == "fitted colour" else "",
                    chi2=score,
                    dof=dof,
                    p=chi2.sf(score, dof),
                    rms_mas=np.sqrt(err @ err / n),
                    max_mas=np.linalg.norm(coords(err), axis=1).max(),
                )
            )
        print(
            key,
            label,
            "factor %.2f +/- %.2f" % (optimum, 1.0 / np.sqrt(slope)),
            "chi-square",
            np.round([q["chi2"] for q in stats[-5:]], 3),
            flush=True,
        )
    return detail, stats


def main():
    rows = [r for r in read("results/indi_extra.csv") if r["calibrated"] == r["quality"] == "True"]
    measurement = []
    stats = []
    for name, subset in [
        ("control", [r for r in rows if r["control"] == "True"]),
        ("extra", [r for r in rows if r["adopt"] == "True"]),
    ]:
        detail, table = evaluate(name, sorted(subset, key=lambda r: r["date"]))
        measurement += detail
        stats += table
    save("results/indi_colour_audit.csv", stats)
    save("results/indi_colour_holdout.csv", measurement)


if __name__ == "__main__":
    main()
