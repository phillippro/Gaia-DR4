import numpy as np, pandas as pd
from pathlib import Path

z = pd.read_parquet("paired.parquet")
f = pd.read_csv("thresholds.csv")
h = pd.read_csv("orbits.csv")
fc = pd.read_csv("forecast.csv")
g = pd.read_csv("geometry.csv").drop_duplicates("source_id")
core = g[g.P.between(345, 385)].source_id
assert not set(g.source_id) & set(pd.read_csv("training.csv").id)
assert len(z) == 116400 and z.source_id.nunique() == 97 and len(h) == 485
if Path("../al/injections.parquet").exists():
    a = pd.read_parquet("../al/injections.parquet")
    assert np.array_equal(a.P.values, z.P.values)
    for j in "012":
        assert np.array_equal(a["rec" + j].values, z["zero" + j].values)
assert np.allclose(f.fpr1, 0.01)
rng = np.random.default_rng(291226)


def perf(d, sc, region):
    cols = [sc + str(j) for j in range(6)]
    r = d[cols].mean().to_numpy()
    a = d.groupby("source_id")[cols].sum().to_numpy()
    n = d.groupby("source_id").size().values
    w = rng.multinomial(len(n), np.ones(len(n)) / len(n), 3000)
    B = w @ a / (w @ n)[:, None]

    def stats(t):
        t = t.T
        return [
            t[3] - t[0],
            t[3] - t[1],
            t[3] - t[2],
            t[3] - t[5],
            (t[3] - t[2]) / (t[0] - t[2]),
        ]

    ci = np.percentile(stats(B), [2.5, 97.5], axis=1).T.flatten()
    return [sc, region, len(d), *r, *stats(r), *ci]


r = []
for sc in ["zero", "predict", "stress", "exact_zero", "exact_predict", "exact_stress"]:
    for k, d in [
        ("full", z),
        ("core", z[z.P.between(345, 385)]),
        ("side", z[~z.P.between(345, 385)]),
        ("gate", z[z.gate]),
        ("faint", z[z.source_id.isin(g[g.G >= 16].source_id)]),
    ] + list(z.groupby("mass")):
        r.append(perf(d, sc, k))
s = pd.DataFrame(
    r,
    columns="scenario region N M0 M1 M2 M3 M4 M5 d30 d31 d32 d35 regain l30 h30 l31 h31 l32 h32 l35 h35 lreg hreg".split(),
)
s.to_csv("eff.csv", index=False)
print(s[s.region == "core"].round(5).to_string(index=False))
print(f.groupby(["scenario", "model"]).FPR.mean().unstack())
o = h.pivot(
    index="source_id",
    columns="model",
    values=["dbic", "mass", "inc", "sigma", "prior_mean", "post_mean", "post_sd_visit"],
)
o.columns = ["%s%d" % p for p in o.columns]
d = g.set_index("source_id").join(o).join(fc.set_index("source_id"))
d.to_csv("candidates.csv")
print("n", len(d))
for name, q in [
    ("all", d),
    ("core", d.loc[core]),
    ("gate", d.loc[d.index.isin(z[z.gate].source_id)]),
]:
    print(name)
    for j in [0, 1, 2, 3, 4]:
        print(
            j,
            *(
                round(x, 4)
                for x in [
                    q["dbic" + str(j)].median(),
                    sum(q["dbic" + str(j)] > 10),
                    q["mass" + str(j)].median(),
                    abs(q["mass" + str(j)] - q.mass0).median(),
                    abs(q["inc" + str(j)] - q.inc0).median(),
                    sum(q["mass" + str(j)] >= 13),
                ]
            )
        )
    for j in [0, 1, 2, 5]:
        v = q.rmse3 / q["rmse" + str(j)] - 1
        boot = rng.choice(v, (5000, len(v)))
        print(
            "forecast vs",
            j,
            sum(v < 0),
            np.round(100 * np.percentile(np.median(boot, axis=1), [2.5, 50, 97.5]), 3),
        )
print(
    d.query(
        "(dbic0>10 and dbic2<=10) or (mass0<13 and mass2>=13) or (dbic0>10 and dbic3<=10)"
    )[
        [
            "P",
            "dbic0",
            "dbic2",
            "dbic3",
            "dbic4",
            "mass0",
            "mass2",
            "mass3",
            "inc3",
            "rmse0",
            "rmse2",
            "rmse3",
        ]
    ]
    .round(3)
    .to_string()
)
print("above", d.query("dbic3>10 and dbic0<=10").index)
print("gate check")
v = pd.read_csv("valgate.csv")
print(v.SSE1.sum() / v.SSE0.sum(), (v.SSE1 < v.SSE0).mean())
print("exact shift", f.fpr1.describe())
