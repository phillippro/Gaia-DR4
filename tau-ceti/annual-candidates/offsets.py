import pandas as pd, numpy as np
from fit import *

a = pd.read_csv("joint.csv")
V = pd.read_csv("visits.csv.gz")
l = pd.read_csv("local.csv").pivot(index="source_id", columns="model", values="bic")
out = []
for row in a.itertuples():
    d = V[V.source_id == row.source_id]
    vals = []
    for X in matrices(d)[0]:
        _, _, r, A = solve(d, X, row.P, row.e, row.M1)
        vals.append(len(d) * np.log(r @ r / len(d)) + (A.shape[1] + 1) * np.log(len(d)))
    out.append(
        [row.source_id, *(-np.diff(vals)), vals[0] - vals[2], *l.loc[row.source_id]]
    )
d = pd.DataFrame(
    out,
    columns="source_id support_AL support_gates support_both free0 free1 free2".split(),
)
d.to_csv("offsets.csv", index=False)
print(d.gt(10).sum())
print(
    d.merge(a)
    .nlargest(6, "support_AL")[
        ["source_id", "support_AL", "support_gates", "free0", "free2", "bic0", "bic2"]
    ]
    .round(2)
)
print(d.merge(a).query("bic0>10 & bic2<=10")[d.columns].round(2).to_string(index=False))
print(
    a.query("ng0>0").eval("abs(i2-i1)").median(),
    a.query("ng0>0").eval("abs(mass2-mass1)").median(),
)
