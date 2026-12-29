from compare import *
from injection import projector
from fit import kepler


def trials(d, row, r, A):
    rng = np.random.default_rng(row.source_id + 1)
    ns = 1200
    lev = (np.linalg.qr(A)[0] ** 2).sum(1)
    r = r / np.sqrt(np.maximum(1 - lev, 0.05))
    g = groups(d)

    def noise(n):
        return r[:, None] * rng.choice([-1, 1], (g.max() + 1, n))[g]

    null = noise(3000)
    test = noise(ns)
    P = rng.uniform(300, 450, ns)
    mass = rng.choice([1.0, 3.0, 5.0, 10.0], ns)
    e = rng.uniform(0, 0.6, ns)
    ci = rng.uniform(-1, 1, ns)
    O, w, phase = rng.uniform(0, 2 * np.pi, (3, ns))
    mp = mass / 1047.5655
    amp = row.plx * mp / (row.M1 + mp) ** (2 / 3) * (P / 365.25) ** (2 / 3)
    x, y = kepler(2 * np.pi * (d.tb.values[:, None] - d.tb.mean()) / P + phase, e)
    aa = x * np.cos(w) - y * np.sin(w)
    bb = (x * np.sin(w) + y * np.cos(w)) * ci
    signal = amp * (
        aa * np.cos(d.psi.values[:, None] - O) + bb * np.sin(d.psi.values[:, None] - O)
    )
    return np.c_[null, signal + test], P, mass, e, ci


def run_trial(d, row, ref, gate):
    X, W, mu, s, cov, r, A = design(d, row, ref, gate)
    # M5 zero mean ablation, keeping posterior predictive covariance.
    X.append(X[0])
    W.append(W[3])
    mu.append(mu[0])
    rng = np.random.default_rng(row.source_id + 9568)
    data, P, mass, e, ci = trials(d, row, r, A)
    z = pd.DataFrame(
        dict(
            source_id=row.source_id, P=P, mass=mass, e=e, ci=ci, gate=X[2].shape[1] > 6
        )
    )
    e0, U = np.linalg.eigh(cov)
    ok = e0 > 1e-14
    draw = mu[3][:, None] + (U[:, ok] * np.sqrt(e0[ok])) @ rng.normal(
        size=(ok.sum(), data.shape[1])
    )
    stress = rng.normal(size=(1, data.shape[1])) * s * 0.5
    # All nuisance models see precisely the same draws. Matched null maximum-power cut.
    record = []
    for j, x in enumerate(X):
        l, m = np.sin(d.psi.values), np.cos(d.psi.values)
        Hs = H(d.tb.values - d.tb.mean(), l, m, grid[:, None], 0, 0)
        Q = np.linalg.qr(W[j] @ x)[0]
        D = W[j] @ Hs
        B = np.linalg.qr(D - Q @ (Q.T @ D))[0].transpose(0, 2, 1).reshape(-1, len(d))
        Z = (np.eye(len(d)) - Q @ Q.T) @ W[j]
        for name, add in [("zero", 0), ("predict", draw), ("stress", stress)]:
            key = name + str(j)
            if (j == 2 and not z.gate.iloc[0]) or (j in (1, 2) and name == "stress"):
                prev = (
                    (name + "1") if j == 2 and not z.gate.iloc[0] else "zero" + str(j)
                )
                z[key] = z[prev]
                z["exact_" + key] = z["exact_" + prev]
                record.append(
                    [
                        row.source_id,
                        name,
                        j,
                        *next(r[3:] for r in record if r[1] + str(r[2]) == prev),
                    ]
                )
                continue
            R = Z @ (data + add - mu[j][:, None])
            score = ((B @ R).reshape(len(grid), 4, -1) ** 2).sum(1) / (R * R).sum(0)
            peak = score.max(0)
            period = grid[score[:, 3000:].argmax(0)]
            cut = np.quantile(peak[:2000], 0.99)
            z[key] = (peak[3000:] > cut) & (abs(period / P - 1) <= 0.05)
            cut1 = np.quantile(peak[2000:3000], 0.99)
            z["exact_" + key] = (peak[3000:] > cut1) & (abs(period / P - 1) <= 0.05)
            record.append(
                [
                    row.source_id,
                    name,
                    j,
                    cut,
                    np.mean(peak[2000:3000] > cut),
                    np.mean(peak[3000:] > cut),
                    cut1,
                    np.mean(peak[2000:3000] > cut1),
                ]
            )
    return z, record


if __name__ == "__main__":
    ref, gate = calib()
    V = pd.read_csv("visits.csv.gz")
    out = []
    rr = []
    for j, row in enumerate(hosts().itertuples()):
        d = V[V.source_id == row.source_id].sort_values("t")
        z, record = run_trial(d, row, ref, gate)
        out.append(z)
        rr += record
        if j % 20 == 0:
            print(j, flush=True)
    z = pd.concat(out, ignore_index=True)
    z.to_parquet("paired.parquet")
    null = pd.DataFrame(
        rr, columns="source_id scenario model threshold FPR detection cut1 fpr1".split()
    )
    null.to_csv("thresholds.csv", index=False)
    print(null.groupby(["scenario", "model"]).FPR.mean().unstack())
    print(z[z.P.between(345, 385)].iloc[:, 6:].mean())
