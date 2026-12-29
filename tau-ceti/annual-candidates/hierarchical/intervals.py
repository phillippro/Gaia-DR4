"""Conditional error experiment: refit M3 on signed residual blocks and fresh nuisance draws."""

from compare import *


def one(row, d, ref, gate, params):
    X, W, mean, s, cov, r, A = design(d, row, ref, gate)
    X = X[0]
    W = W[3]
    err_scale = np.sqrt(np.maximum(0.05, 1 - (np.linalg.qr(A)[0] ** 2).sum(1)))
    t = d.tb.values - d.tb.mean()
    l = np.sin(d.psi.values)
    m = np.cos(d.psi.values)

    def mat(phi):
        return np.c_[X, H(t, l, m, row.P, row.e, phi)]

    B = mat(params.phase)
    b = np.linalg.lstsq(W @ B, W @ (d.y.values - mean[3]), rcond=None)[0]
    rng = np.random.default_rng(row.source_id + 27123)
    g = groups(d)
    N = 500
    eps = (r / err_scale)[:, None] * rng.choice([-1, 1], (g.max() + 1, N))[g]
    v, U = np.linalg.eigh(cov)
    shifts = (U * np.sqrt(np.maximum(0, v))) @ rng.normal(size=(len(v), N))
    Y = W @ ((B @ b)[:, None] + eps + shifts)
    best = np.full(N, np.inf)
    coef = np.zeros((len(b), N))
    for phi in params.phase + np.arange(96) * 2 * np.pi / 96:
        D = W @ mat(phi)
        beta = np.linalg.pinv(D) @ Y
        score = ((Y - D @ beta) ** 2).sum(0)
        mask = score < best
        best[mask] = score[mask]
        coef[:, mask] = beta[:, mask]
    _, inc, M = derived(coef, row.P, row.M1)
    return [
        row.source_id,
        *np.nanpercentile(M, [16, 50, 84]),
        *np.nanpercentile(inc, [16, 50, 84]),
        np.mean(M > 13),
    ]


if __name__ == "__main__":
    ref, gate = calib()
    V = pd.read_csv("visits.csv.gz")
    par = pd.read_csv("orbits.csv").query("model==3").set_index("source_id")
    z = [
        one(r, V[V.source_id == r.source_id], ref, gate, par.loc[r.source_id])
        for r in hosts().itertuples()
    ]
    pd.DataFrame(
        z, columns="source_id mass16 mass50 mass84 inc16 inc50 inc84 above13".split()
    ).to_csv("intervals.csv", index=False)
