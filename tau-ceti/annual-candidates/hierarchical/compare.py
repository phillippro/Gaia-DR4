from model import *
from fit import matrices, solve, derived, groups, H, proj
from injection import grid
from scipy.optimize import minimize_scalar
from pathlib import Path
import sys


def gate_data():
    m = pd.read_csv("switch.csv").query("switch").set_index("id")
    # Select by deterministic random ordering, before inspecting AL residuals.
    m = m.sort_index().sample(frac=1, random_state=912).iloc[:1000]
    d = pd.read_parquet("small")
    d = d[d.id.isin(m.index)].sort_values(["id", "t"])
    assert not set(d.id) & set(pd.read_csv("colors.csv").source_id)
    m.to_csv("training.csv")
    d.to_parquet("training.parquet", index=False)
    return d, m


def calib():
    ref = train_ref(pd.read_csv("refs.csv").query("not excluded"))
    data = pd.read_parquet("training.parquet")
    meta = pd.read_csv("training.csv").set_index("id")
    gate = train_gate(data, meta)
    return ref, gate


def design(d, row, ref, gate):
    X = matrices(d)[0]
    v, b, r, A = solve(d, X[2], row.P, row.e, row.M1)
    sigma = np.sqrt((r @ r) / (len(r) - A.shape[1] - 1))
    mean, cov = prior(d, row, ref, gate)
    I = np.eye(len(d))
    return (
        X + [X[0], X[0]],
        [I, I, I, whiten(cov, sigma), whiten(4 * cov, sigma)],
        [np.zeros(len(d))] * 3 + [mean, mean],
        sigma,
        cov,
        r,
        A,
    )


def orbit(d, row, X, W, mean, sigma, scale):
    t = d.tb.values - d.tb.mean()
    l = np.sin(d.psi.values)
    m = np.cos(d.psi.values)
    y = W @ (d.y.values - mean)
    U = W @ X

    def matrix(w):
        return np.c_[U, W @ H(t, l, m, row.P, row.e, w)]

    def obj(w):
        return np.sum(proj(matrix(w), y) ** 2)

    init = min(np.arange(48) * np.pi / 24, key=obj)
    w = minimize_scalar(obj, bounds=(init - 0.135, init + 0.135), method="bounded").x
    A = matrix(w)
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    r = y - A @ b
    r0 = proj(U, y)
    amp, inc, M = derived(b, row.P, row.M1)
    db = len(y) * np.log(r0 @ r0 / (r @ r)) - 5 * np.log(len(y))
    # Conditional on the estimated noise scale, the intercept and gate effects have been integrated.
    pred = mean + (np.eye(len(d)) - W @ W) @ (
        d.y.values - mean - np.c_[X, H(t, l, m, row.P, row.e, w)] @ b
    )
    return [
        row.source_id,
        scale,
        db,
        M,
        inc,
        amp,
        b[4],
        w,
        sigma,
        mean.mean(),
        pred.mean(),
        pred.std(),
    ]


def run():
    ref, gate = calib()
    data = pd.read_parquet("training.parquet")
    meta = pd.read_csv("training.csv").set_index("id")
    gval = gate_validation(data, meta)
    gval.to_csv("valgate.csv", index=False)
    print(
        len(meta), len(data), meta.hip.sum(), gate[2], gval.SSE1.sum() / gval.SSE0.sum()
    )
    gs = data[GG].sum().values
    pd.DataFrame(
        dict(
            gate=range(13),
            equiv=gs,
            mean=gate[0],
            SD=np.sqrt(np.diag(gate[1])),
            tau=gate[2],
        )
    ).to_csv("gatepost.csv", index=False)
    V = pd.read_csv("visits.csv.gz")
    out = []
    for row in hosts().itertuples():
        d = V[V.source_id == row.source_id].sort_values("t")
        X, W, mu, s, cov, _, _ = design(d, row, ref, gate)
        for j in range(5):
            out.append(orbit(d, row, X[j], W[j], mu[j], s, j))
    z = pd.DataFrame(
        out,
        columns="source_id model dbic mass inc amp plx phase sigma prior_mean post_mean post_sd_visit".split(),
    )
    z.to_csv("orbits.csv", index=False)
    print(z.groupby("model")[["dbic", "mass", "inc"]].median())
    print(z[z.dbic > 10].groupby("model").size())


def hosts():
    return (
        pd.read_csv("geometry.csv")
        .drop_duplicates("source_id")
        .merge(
            pd.read_csv("colors.csv")[["source_id", "c"]],
            on="source_id",
            validate="one_to_one",
        )
    )


if __name__ == "__main__":
    if "prepare" in sys.argv:
        gate_data()
    run()
