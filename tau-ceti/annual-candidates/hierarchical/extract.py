"""Reduce the earlier 16,606-source reference set to AL intercept estimates."""

import numpy as np, pandas as pd, gzip, json, glob
from pathlib import Path


def baseline(t, psi, pf, acc=True):
    a, b = np.sin(psi), np.cos(psi)
    t = (t - np.mean(t)) / np.std(t)
    X = np.array([a, b, t * a, t * b, pf]).T
    if acc:
        X = np.c_[X, t * t * a, t * t * b, t**3 * a, t**3 * b]
    return X


def offset(t, psi, pf, y, acc):
    X = baseline(t, psi, pf, acc)
    X = np.c_[X, np.ones(len(X))]
    q = np.ones(len(y), bool)
    for i in range(3):
        if q.sum() < X.shape[1] + 3:
            return np.nan, np.nan, 0
        A = X[q]
        u = y[q]
        L = np.linalg.pinv(A)
        beta = L @ u
        r = u - A @ beta
        scale = np.median(abs(r - np.median(r))) * 1.4826
        if i == 2 or max(abs(r)) < 6 * scale:
            break
        q[q] = abs(r) < 6 * scale
    h = (A * L.T).sum(1)
    groups = np.cumsum(np.r_[True, np.diff(t[q]) > 1 / 365.25])
    v = np.bincount(groups, weights=r * L[-1] / np.sqrt(np.maximum(1 - h, 0.05)))
    se = max(np.linalg.norm(v), np.std(r) * np.linalg.norm(L[-1]) * 0.7, 0.0005)
    return beta[-1], se, len(r)


if __name__ == "__main__":
    idx = pd.read_csv("../merged.csv").set_index("id")
    target = pd.read_csv("../al/joint.csv").source_id
    sel = pd.read_csv("../selection.csv").set_index("source_id")
    meta = pd.read_csv("stars.csv").set_index("source_id")
    fields = json.load(gzip.open("../SB.json.gz"))
    hip = pd.concat(
        [pd.read_parquet(f) for f in sorted(glob.glob("../HipDR4/al/*.parquet"))]
    ).drop_duplicates(["source_id", "transit_id"])
    out = []

    def add(i, G, c, t, s, p, y, hip):
        assert len(t) == idx.at[i, "n"]
        x = np.argsort(t)
        o, se, n = offset(*[np.asarray(a)[x] for a in (t, s, p, y)], hip)
        out.append([i, G, c, o, se, n, hip])

    seen = set()
    for id, v in fields.items():
        i = int(id)
        if i not in idx.index:
            continue
        e = v["epochs"]
        add(
            i,
            sel.at[i, "phot_g_mean_mag"],
            sel.at[i, "bp_rp"],
            *[e[k] for k in ["t_ast_yr", "psi", "plx_factor", "ast_obs"]],
            False
        )
        seen.add(i)
    for i, d in hip.groupby("source_id"):
        if i in seen:
            continue
        add(
            i,
            meta.at[i, "phot_g_mean_mag"],
            meta.at[i, "bp_rp"],
            d.t,
            d.psi,
            d.pf,
            d.y,
            True,
        )
    df = pd.DataFrame(out, columns="id G c b se n hip".split())
    assert set(df.id) == set(idx.index)
    df["excluded"] = df.id.isin(target)
    df.to_csv("refs.csv", index=False)
    print(df.isna().sum())
    print(
        df.groupby(df.G.astype(int)).agg(
            {"b": ["size", "median", "std"], "se": "median"}
        )
    )
    m = pd.read_parquet("../raw/OpenOrbit_DR4_NSS/candidates.parquet")
    m.loc[target, ["c", "G"]].to_csv("colors.csv")
