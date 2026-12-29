"""Out-of-time prediction of the actual candidate measurements, conditional on P,e."""

from compare import *


def blocked(d, row, ref, gate):
    d = d.sort_values("t")
    X = matrices(d)[0]
    X = X + [X[0], X[0], X[0]]
    days = d.tb.values - d.tb.mean()
    l = np.sin(d.psi.values)
    m = np.cos(d.psi.values)
    y = d.y.values
    mean, cov = prior(d, row, ref, gate)
    block = np.floor((days - days.min()) / 365.25).astype(int)
    pred = np.full((len(d), 6), np.nan)
    for k in np.unique(block):
        tr = block != k
        te = ~tr
        if tr.sum() < 22:
            continue
        # Estimate noise only on training residuals. The gate pattern and sampling are known designs.
        _, _, r, A = solve(d[tr], X[2][tr], row.P, row.e, row.M1)
        sigma = np.sqrt(r @ r / (tr.sum() - A.shape[1] - 1))
        for j, x in enumerate(X):
            if j == 2 and x.shape[1] == 6:
                pred[te, 2] = pred[te, 1]
                continue
            C = cov * (4 if j == 4 else 1) if j >= 3 else np.zeros_like(cov)
            mu = mean if j in [3, 4] else mean * 0
            W = whiten(C[tr][:, tr], sigma) if j >= 3 else np.eye(tr.sum())
            Y = W @ (y - mu)[tr]

            def mat(phi):
                return np.c_[x, H(days, l, m, row.P, row.e, phi)]

            def rss(phi):
                err = proj(W @ mat(phi)[tr], Y)
                return err @ err

            start = min(np.arange(32) * 2 * np.pi / 32, key=rss)
            phi = minimize_scalar(
                rss, bounds=(start - 0.2, start + 0.2), method="bounded"
            ).x
            B = mat(phi)
            fit = B @ np.linalg.lstsq(W @ B[tr], Y, rcond=None)[0] + mu
            pred[te, j] = fit[te] + C[te][:, tr] @ W @ W @ (y - fit)[tr] / sigma**2
    return [row.source_id, *np.sqrt(np.nanmean((pred - y[:, None]) ** 2, axis=0))]


if __name__ == "__main__":
    ref, gate = calib()
    V = pd.read_csv("visits.csv.gz")
    z = pd.DataFrame(
        [
            blocked(V[V.source_id == r.source_id], r, ref, gate)
            for r in hosts().itertuples()
        ],
        columns=["source_id"] + ["rmse" + str(j) for j in range(6)],
    )
    z.to_csv("forecast.csv", index=False)
    print(z.shape)
