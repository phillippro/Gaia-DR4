"""Paired blind recovery on residuals at actual DR4 visits. Run with OPENBLAS_NUM_THREADS=1."""

from fit import *
import sys

grid = np.unique(np.r_[np.arange(300.0, 451.0, 3.0), 365.25])


def projector(d, X):
    t = d.tb.values - d.tb.mean()
    l = np.sin(d.psi.values)
    m = np.cos(d.psi.values)
    Hs = H(t, l, m, grid[:, None], 0, 0)
    Q = np.linalg.qr(X)[0]
    U = np.linalg.qr(Hs - Q @ (Q.T @ Hs))[0]
    U = U.transpose(0, 2, 1).reshape(-1, len(d))

    def search(y):
        R = y - Q @ (Q.T @ y)
        power = ((U @ R).reshape(len(grid), 4, -1) ** 2).sum(1) / (R * R).sum(0)
        return power.max(0), grid[power.argmax(0)]

    return search


def inject(d, row, ns=1200):
    rng = np.random.default_rng(row.source_id + 1)
    X, ref, active = matrices(d)
    v, b, r, A = solve(d, X[-1], row.P, row.e, row.M1)
    lev = (np.linalg.qr(A)[0] ** 2).sum(1)
    r = r / np.sqrt(np.maximum(1 - lev, 0.05))
    g = groups(d)

    def noise(n):
        return r[:, None] * rng.choice([-1, 1], (g.max() + 1, n))[g]

    null = noise(3000)
    noise_y = noise(ns)
    P = rng.uniform(300, 450, ns)
    mass0 = rng.choice([1.0, 3.0, 5.0, 10.0], ns)
    e = rng.uniform(0, 0.6, ns)
    ci = rng.uniform(-1, 1, ns)
    O, w, phase = rng.uniform(0, 2 * np.pi, (3, ns))
    mp = mass0 / 1047.5655
    amp = row.plx * mp / (row.M1 + mp) ** (2 / 3) * (P / 365.25) ** (2 / 3)
    x, y = kepler(2 * np.pi * (d.tb.values[:, None] - d.tb.mean()) / P + phase, e)
    aa = x * np.cos(w) - y * np.sin(w)
    bb = (x * np.sin(w) + y * np.cos(w)) * ci
    signal = amp * (
        aa * np.cos(d.psi.values[:, None] - O) + bb * np.sin(d.psi.values[:, None] - O)
    )
    z = pd.DataFrame(
        dict(
            source_id=row.source_id,
            gate=len(active) > 0,
            P=P,
            mass=mass0,
            e=e,
            ci=ci,
            amp=amp,
        )
    )
    record = []
    for j, xx in enumerate(X):
        if j == 2 and not len(active):
            for k in ["rec", "det", "best"]:
                z[k + "2"] = z[k + "1"]
            record.append([row.source_id, j, *record[-1][2:]])
            continue
        search = projector(d, xx)
        nscore, _ = search(null)
        thr = np.quantile(nscore[:2000], 0.99)
        score, period = search(signal + noise_y)
        z["det" + str(j)] = score > thr
        z["best" + str(j)] = period
        z["rec" + str(j)] = (score > thr) & (abs(period / P - 1) <= 0.05)
        record.append([row.source_id, j, thr, np.mean(nscore[2000:] > thr)])
    return z, record


if __name__ == "__main__":
    from pathlib import Path
    import hashlib

    Path("sim").mkdir(exist_ok=True)
    V = pd.read_csv("visits.csv.gz")
    out = []
    rr = []
    for row in pd.read_csv("geometry.csv").drop_duplicates("source_id").itertuples():
        d = V[V.source_id == row.source_id].sort_values("t")
        if len(d) < 20:
            continue
        path = Path(
            "sim/"
            + str(row.source_id)
            + "_"
            + hashlib.md5(d.values.tobytes()).hexdigest()[:10]
            + ".parquet"
        )
        if not path.exists():
            z, record = inject(d, row)
            pd.DataFrame(
                record, columns=["source_id", "model", "threshold", "FPR"]
            ).to_csv(path.with_suffix(".csv"), index=False)
            z.to_parquet(path)
        out.append(pd.read_parquet(path))
        rr.append(pd.read_csv(path.with_suffix(".csv")))
    z = pd.concat(out)
    z.to_parquet("injections.parquet")
    rr = pd.concat(rr)
    rr.to_csv("null.csv", index=False)
    print(rr.groupby("model").FPR.mean())
