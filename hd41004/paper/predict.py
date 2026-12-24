"""Predict Gaia observations conditional on the published RVs and candidate periods.

A planet is already included in the velocity fit. The reference astrometric
model has the same nuisance terms and adds no planetary displacement.
All logarithms are natural. The 27 left-out groups have overlapping training
sets, so their log scores cannot be treated as independent likelihoods.
"""
import argparse
import numpy as np
from scipy.special import logsumexp
from observations import OUT, CACHE, b, read
from doppler import SEEDS, PERIODS

METHODS = (
    "empirical",
    "gaia",
    "pilot",
    "low_q",
    "pilot_q",
    "high_q",
    "speckle",
    "no2014",
    "recent",
    "detector",
    "alternate",
    "direct",
    "emp_single",
    "emp_flipped",
)


def observed():
    rows = read("transits.tsv")
    return {
        k: np.array(
            [r[k] for r in rows],
            dtype=str if k == "transit_id" else int if k in ("group", "n") else float,
        )
        for k in rows[0]
    }


def design(d, tag="standard"):
    t, h = d["t"], d["h"]
    s, c = np.sin(h), np.cos(h)
    X = np.c_[s, c, d["p"], t * s, t * c, d["c"], s * t * t, c * t * t]
    if tag != "no_harmonic":
        X = np.c_[X, np.sin(3 * h), np.cos(3 * h)]
    if tag == "jerk":
        X = np.c_[X, s * t ** 3, c * t ** 3]
    return X


def groups(d, days=4):
    return np.cumsum(np.r_[True, np.diff(d["bjd_tcb"]) > days])


def covariance(G, rho):
    return (1 - rho) * np.eye(len(G)) + rho * (G[None, :] == G[:, None])


def residual_matrix(X, C):
    """R = C^-1 - C^-1 X (X^T C^-1 X)^-1 X^T C^-1."""
    A = np.linalg.solve(np.linalg.cholesky(C), np.eye(len(C)))
    if np.linalg.matrix_rank(A @ X) != X.shape[1]:
        raise ValueError("nuisance design rank loss")
    Q = np.linalg.qr(A @ X)[0]
    return A.T @ (np.eye(len(C)) - Q @ Q.T) @ A


def kepler_design(t, h, period, e=0.74):
    mean = b.TAU * (t[None, :] * b.YEAR / period + np.arange(180)[:, None] / 180)
    E = b.kepler(mean, e)
    x, z = np.cos(E) - e, np.sqrt(1 - e ** 2) * np.sin(E)
    s, c = np.sin(h), np.cos(h)
    return np.stack([s * x, s * z, c * x, c * z], axis=2)


def flexible(d, methods=METHODS, periods=PERIODS, e=0.74, write=True):
    """The pilot comparison. Optimize phase on the training rows of each fold."""
    X = design(d)
    Y = np.array([d[k] for k in methods]).T
    G = d["group"]
    assert np.array_equal(G, groups(d))
    grid = {per: kepler_design(d["t"], d["h"], per, e) for per in periods}
    records = []
    predictions = []
    fits = {}
    for k in [0] + list(np.unique(G)):
        train = G != k
        test = G == k if k else train
        A = X[train]
        B = Y[train]
        pin = np.linalg.pinv(A)
        R = B - A @ (pin @ B)
        base = Y[test] - X[test] @ (pin @ B)
        fits[k] = {0: base}
        for period, U in grid.items():
            V = U[:, train]
            K = V - A @ (pin @ V)
            coef = np.linalg.pinv(K) @ R
            rss = np.mean((R - K @ coef) ** 2, axis=1)
            ix = np.argmin(rss, axis=0)
            pred = np.column_stack(
                [(U[i, test] - X[test] @ pin @ V[i]) @ coef[i, :, l] for l, i in enumerate(ix)]
            )
            fits[k][period] = base - pred
        for l, tid in enumerate(d["transit_id"][test]):
            predictions.append(
                dict(
                    sample="test" if k else "fit",
                    transit_id=tid,
                    group=int(G[test][l]),
                    **{str(p): fits[k][p][l, 0] for p in (0, *periods)},
                )
            )
    for period in (0, *periods):
        train = fits[0][period]
        test = np.vstack([fits[k][period] for k in np.unique(G)])
        for col, key in enumerate(methods):
            y = test[:, col]
            records.append(
                dict(
                    reduction=key,
                    P=period,
                    training_rms=np.sqrt(np.mean(train[:, col] ** 2)),
                    test_rms=np.sqrt(np.mean(y ** 2)),
                    test_mae=np.mean(abs(y)),
                    equal_group_rms=np.sqrt(
                        np.mean([np.mean(y[G == g] ** 2) for g in np.unique(G)])
                    ),
                )
            )
    if write:
        b.write_table(OUT / "flexible_fits.tsv", records)
        b.write_table(OUT / "flexible_residuals.tsv", predictions)
    return records


def projected(a, cos_i, node, t, h):
    """Stellar orbit in along-scan and across-scan mas. Node east of north."""
    P, e, f, omega, K = a.T[:, :, None]
    u, v, _ = b.ellipse(b.TAU * ((t[None, :] - b.REF_A) / P - f), e, omega)
    alpha = (
        K
        * P
        * 86400
        * np.sqrt(1 - e * e)
        * 25.17
        / (b.TAU * b.AU * np.sqrt(1 - cos_i[:, None] ** 2))
    )
    sin, cos = np.sin(h[None, :] - node[:, None]), np.cos(h[None, :] - node[:, None])
    al = alpha * (u * cos + v * cos_i[:, None] * sin)
    ac = alpha * (u * sin - v * cos_i[:, None] * cos)
    return al, ac, alpha[:, 0]


def orbits(d, tag, period, seed, repeats=1):
    """Balance opposing nodes to reduce noise in the orientation integral."""
    rv = np.load(CACHE / f"rv_{tag}_{period}_{seed}.npy")
    rng = np.random.default_rng(5904 + seed + period)
    a = np.tile(rv, (repeats, 1))
    ci = rng.uniform(-1, 1, len(a))
    node = rng.uniform(0, b.TAU, len(a))
    al, ac, alpha = projected(a, ci, node, d["bjd_tcb"], d["h"])
    return np.vstack([al, -al]), np.vstack([ac, -ac]), np.tile(alpha, 2)


def logavg(lw):
    return logsumexp(lw, axis=0) - np.log(len(lw))


def scores(X, C, G, Y, S):
    """Schur complement group deletion with a common projected variance.

    Y is n x reductions, S is draws x n. Relative log marginal predictive
    densities equal log R(full) - log R(training). Each R integrates over
    the original RV-only posterior, node, inclination, nuisance and scale.
    """
    nu = len(X) - X.shape[1]
    R = residual_matrix(X, C)
    # Center first to avoid subtracting large proper-motion terms.
    Y = Y - X @ (np.linalg.pinv(X) @ Y)
    Ry = R @ Y
    rs = S @ R
    s0 = (Y * Ry).sum(axis=0)
    ss = s0[None, :] + np.einsum("ij,ij->i", S, rs)[:, None] - 2 * rs @ Y
    lw = -nu / 2 * np.log(ss / s0)
    full = logavg(lw)
    full_ess = np.exp(2 * logsumexp(lw, axis=0) - logsumexp(2 * lw, axis=0))
    data = []
    for k in np.unique(G):
        j = np.flatnonzero(G == k)
        M = np.linalg.inv(R[np.ix_(j, j)])
        ref = M @ Ry[j]
        orbr = rs[:, j] @ M
        null = s0 - (Ry[j] * ref).sum(axis=0)
        alt = (
            ss
            + (null - s0)[None, :]
            - np.einsum("ij,ij->i", orbr, rs[:, j])[:, None]
            + 2 * orbr @ Ry[j]
        )
        z = -(nu - len(j)) / 2 * np.log(alt / null)
        train = logavg(z)
        wt = np.exp(z - train) / len(z)
        pred = orbr.T @ wt
        ess = 1 / np.sum(wt * wt, axis=0)
        if not np.isfinite(z).all():
            raise ValueError("nonfinite training likelihood")
        data.append((int(k), j, ref, pred, train, ess))
    return full, full_ess, data


def pool(reps, G, methods, info):
    """Pool equal-size prior samples, with model-specific training weights."""
    summary = []
    folds = []
    detail = []
    F = np.stack([r[0] for r in reps])
    full = logavg(F)
    results = []
    for items in zip(*(r[2] for r in reps)):
        k, j, base = items[0][:3]
        T = np.stack([row[4] for row in items])
        wt = np.exp(T - logsumexp(T, axis=0))
        estimate = np.einsum("ij,ikj->kj", wt, np.stack([row[3] for row in items]))
        score = full - logavg(T)
        results.append((j, base, base - estimate, score))
        for ix, name in enumerate(methods):
            folds.append(
                dict(
                    **info,
                    method=name,
                    group=k,
                    n=len(j),
                    log_score=score[ix],
                    ref_sse=np.sum(base[:, ix] ** 2),
                    pred_sse=np.sum((base - estimate)[:, ix] ** 2),
                )
            )
    y = np.vstack([r[1] for r in results])
    e = np.vstack([r[2] for r in results])
    score = np.array([r[3] for r in results])
    gr = G[np.concatenate([r[0] for r in results])]
    for i, r in enumerate(reps):
        sc = np.sum([r[0] - a[4] for a in r[2]], axis=0)
        for ix, name in enumerate(methods):
            detail.append(
                dict(
                    **info,
                    method=name,
                    seed=SEEDS[i],
                    lnR=F[i, ix],
                    full_ess=r[1][ix],
                    min_fold_ess=min(row[5][ix] for row in r[2]),
                    sum_log_score=sc[ix],
                )
            )
    for ix, name in enumerate(methods):
        avg = lambda zz: np.sqrt(np.mean(zz[:, ix] ** 2))
        block = lambda zz: np.sqrt(np.mean([np.mean(zz[gr == k, ix] ** 2) for k in np.unique(gr)]))
        summary.append(
            dict(
                **info,
                method=name,
                groups=len(score),
                lnR=full[ix],
                sum_log_score=score[:, ix].sum(),
                positive_groups=int(sum(score[:, ix] > 0)),
                min_score=min(score[:, ix]),
                max_score=max(score[:, ix]),
                null_rms=avg(y),
                prediction_rms=avg(e),
                null_equal_group_rms=block(y),
                prediction_equal_group_rms=block(e),
                min_ess=min(r["min_fold_ess"] for r in detail if r["method"] == name),
            )
        )
    return summary, folds, detail


def analyses(rv):
    if rv == "trend":
        yield "standard", 0.0, 4, METHODS
        for name, rho, days in (
            ("standard", 0.5, 4),
            ("standard", 0.0, 1),
            ("standard", 0.0, 10),
            ("jerk", 0.0, 4),
            ("no_harmonic", 0.0, 4),
        ):
            yield name, rho, days, ("empirical", "gaia")
    else:
        yield "standard", 0.0, 4, ("empirical",)


def evaluate(d, period, tag, repeats, alls, transform=None):
    print(tag, period, flush=True)
    samples = [orbits(d, tag, period, seed, repeats) for seed in SEEDS]
    for name, rho, days, methods in analyses(tag):
        if transform and (name != "standard" or rho != 0 or days != 4):
            continue
        G = groups(d, days)
        C = covariance(G, rho)
        X = design(d, name)
        if transform:
            methods = ("empirical",)
        Y = np.column_stack([d[k] for k in methods])
        res = [scores(X, C, G, Y, transform(al, ac) if transform else al) for al, ac, a in samples]
        info = dict(rv=tag, P=period or "free", design=name, rho=rho, days=days)
        result = pool(res, G, methods, info)
        if name == "standard" and rho == 0 and days == 4:
            print(
                {
                    k: round(float(v), 5)
                    for k, v in result[0][0].items()
                    if k in ("lnR", "sum_log_score", "null_rms", "prediction_rms", "min_ess")
                },
                flush=True,
            )
        for table, rows in zip(alls, result):
            table.extend(rows)


def run(tags, repeats, suffix=""):
    d = observed()
    flexible(d)
    all_tables = [[], [], []]
    for tag in tags:
        for period in (*PERIODS, 0):
            evaluate(d, period, tag, repeats, all_tables)
        for name, rows in zip(("scores", "group_scores", "score_checks"), all_tables):
            b.write_table(OUT / f"{name}{suffix}.tsv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--repeats", type=int, default=2)
    p.add_argument("--primary", action="store_true")
    opts = p.parse_args()
    run(
        ("trend",) if opts.primary else ("trend", "constant", "secondary"),
        opts.repeats,
        suffix="_primary" if opts.primary else "",
    )
