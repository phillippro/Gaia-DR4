"""Synthetic follow-up on draws from the real system. Assumes no additional companion.
Nonlinear regularized refits using a moment-matched Gaia AL + RV prior and free offset.
"""

from design import *


def centered(x):
    return x - x.mean(-1, keepdims=True)


def fit(t, y, sig, mu, L, projection):
    z = np.zeros((len(y), 5))
    for j in range(6):
        x = mu + z @ L.T
        r = (y - calc(x, t)) @ projection / sig
        H = projection @ grad(x, t, L) / sig
        G = H.swapaxes(-2, -1)
        step = np.linalg.solve(np.eye(5) + G @ H, (G @ r[:, :, None] - z[:, :, None]))[
            ..., 0
        ]
        z += step
    change = np.linalg.norm(step, axis=1)
    # Very weak two-instrument configurations can stall. Retain the lower-cost
    # minimum from the Gaia center and the iterated solution in those cases.
    if np.any(change > 0.01):
        from scipy.optimize import least_squares

        for i in np.flatnonzero(change > 0.01):

            def fun(v):
                return np.r_[v, (y[i] - calc(mu + L @ v, t)) @ projection / sig]

            def jac(v):
                return np.vstack(
                    [np.eye(5), -projection @ grad(mu + L @ v, t, L) / sig]
                )

            sols = [
                least_squares(fun, seed, jac=jac, max_nfev=100)
                for seed in [np.zeros(5), z[i]]
            ]
            opt = min(sols, key=lambda o: o.cost)
            assert opt.success
            z[i] = opt.x
            step2 = np.linalg.solve(opt.jac.T @ opt.jac, opt.jac.T @ opt.fun)
            change[i] = np.linalg.norm(step2)
    return mu + z @ L.T, change


def noise(n):
    return np.random.default_rng(20270102).normal(size=[n, 8])


def window(d, idx, mids, hh, prob):
    # A fixed interval is chosen with the original TESS probabilities. A dynamic interval
    # clips the revised center to ensure its two edges are inside the visible night.
    vis = pd.read_csv(nights).set_index("cycle").loc[347]
    lo, hi = bary([vis.start_CST, vis.end_CST])
    left = (d.tc + 347 * d.P - (d.duration_h / 2 + 0.5) / 24).values
    right = (d.tc + 347 * d.P + (d.duration_h / 2 + 0.5) / 24).values
    valid = d.b.values < 1
    rows = []
    for h in hh:
        w = h / 24
        starts = np.r_[np.arange(lo, hi - w, 1 / 1440), hi - w]
        pts = np.flatnonzero(valid)
        scores = np.array(
            [
                d.wt.values[pts] @ ((left[pts] >= a) & (right[pts] <= a + w))
                for a in starts
            ]
        )
        best = starts[scores.argmax()]
        start = np.clip(mids - w / 2, lo, hi - w)
        success = (left[idx] >= start) & (right[idx] <= start + w)
        baseline = (left[idx] >= best) & (right[idx] <= best + w)
        start_cst = pd.Timestamp(vis.start_CST) + pd.Timedelta(days=best - lo)
        rows.append(
            dict(
                block_h=h,
                best_fixed_start_CST=start_cst.round("min"),
                best_fixed_exact=scores.max(),
                adaptive=success.mean() * prob,
                adaptive_se=success.std() / np.sqrt(len(idx)) * prob,
                delta_p=(success.astype(int) - baseline).mean() * prob,
                full_night_prior=d.wt.values @ (valid & (left >= lo) & (right <= hi)),
            )
        )
    return rows


def run(path):
    d = pd.read_csv(path)
    plans = pd.read_csv(D / "plans.csv")
    mu = d[F].mean().values
    L = np.linalg.cholesky(d[F].cov().to_numpy())
    # Same truths across strategies, with and without a disk-crossing selection.
    n = 4096
    w = d.wt.values * (d.b.values < 1)
    rng = np.random.default_rng(210127)
    idx = np.r_[rng.choice(len(d), n, p=w / w.sum()), rng.choice(len(d), n)]
    truth = d[F].values[idx]
    eps = noise(2 * n)
    phase = rng.random(2 * n) * TAU
    sigma = []
    slots = []
    actions = []
    for name, p in plans.groupby("plan", sort=False):
        if (
            not name.startswith("robust")
            and p.design_kms.iloc[0] in [0.1, 2.0]
            and len(p) not in (3, 4, 6)
        ):
            continue
        actions.append((name, name, p.design_kms.iloc[0], None))
    for nn in [4, 6]:
        r = "robust_" + str(nn)
        for s in [0.2, 1.0, 2.0]:
            actions.append((r, r, s, None))
        for i in range(nn):
            actions.append((r, r + "_drop" + str(i + 1), 0.5, i))
        for mode in ["activity", "two_offsets", "late_shift"]:
            actions.append((r, r + "_" + mode, 0.5, mode))
    for plan, tag, sig, mode in actions:
        p = plans[plans.plan == plan]
        t = p.BTJD.values
        j = np.arange(len(t))
        if type(mode) == int:
            j = np.delete(j, mode)
            t = t[j]
        proj = np.eye(len(t)) - 1 / len(t)
        if mode == "two_offsets":
            a = (j >= len(t) // 2).astype(float)
            a = a - a.mean()
            proj -= np.outer(a, a) / (a @ a)
        y = calc(truth, t) + sig * eps[:, j] + 18.5
        if mode == "activity":
            y += 0.5 * np.sin(
                TAU * (t - truth[:, 1, None]) / truth[:, 0, None] + phase[:, None]
            )
        if mode == "late_shift":
            y[:, len(t) // 2 :] += 0.5
        pred, conv = fit(t, y, sig, mu, L, proj)
        for cy in [347, 350]:
            err = ((pred[:, 0] - truth[:, 0]) * cy + pred[:, 1] - truth[:, 1]) * 1440
            for lab, chunk in [("cross_TESS", slice(0, n)), ("gaia", slice(n, None))]:
                x = err[chunk]
                q = np.quantile(np.abs(x), [0.5, 0.68, 0.90, 0.95])
                sigma.append(
                    dict(
                        plan=tag,
                        noise_kms=sig,
                        n_rv=len(t),
                        truth=lab,
                        cycle=cy,
                        n=n,
                        bias_min=x.mean(),
                        rmse_min=np.sqrt(np.mean(x * x)),
                        median_abs_min=q[0],
                        abs68_min=q[1],
                        abs90_min=q[2],
                        abs95_min=q[3],
                        p15=(abs(x) <= 15).mean(),
                        p30=(abs(x) <= 30).mean(),
                        p60=(abs(x) <= 60).mean(),
                        p_last_step_gt01=(conv[chunk] > 0.01).mean(),
                    )
                )
        if tag in [
            "robust_4",
            "robust_6",
            "robust_6_activity",
            "fit_3_500",
        ] and sig in [0.5, 1.0]:
            for row in window(
                d,
                idx[:n],
                pred[:n, 1] + 347 * pred[:n, 0],
                [3.0, 4.0, 5.0, 6.0],
                w.sum(),
            ):
                slots.append(dict(plan=tag, noise_kms=sig, **row))
        print(
            tag,
            sig,
            round(sigma[-4]["abs68_min"], 2),
            round(sigma[-4]["p30"], 4),
            flush=True,
        )
    pd.DataFrame(sigma).to_csv(D / "trials.csv", index=False, float_format="%.9g")
    pd.DataFrame(slots).to_csv(D / "blocks.csv", index=False, float_format="%.9g")


if __name__ == "__main__":
    nights = (
        sys.argv[2] if len(sys.argv) > 2 else D.parents[1] / "tic/results/nights.csv"
    )
    run(sys.argv[1])
