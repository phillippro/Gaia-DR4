import json, glob, numpy as np, pandas as pd
from scipy.special import logsumexp

o = []
for name in sorted(glob.glob("*.json")):
    r = json.load(open(name))
    o.append(r)
df = pd.DataFrame(o)
df["lnZGR"] = df.lnZ0 + df.GR
df["BF"] = np.exp(df.GR)
df.to_csv("evidence.csv", index=False)
rows = []
for n in [1, 22, 4]:
    a = np.vstack([np.loadtxt(f"{n}_{i}.csv", delimiter=",") for i in [101, 252]])
    for col, v in zip(open("1_101.csv").readline().strip("# \n").split(","), a.T[:-1]):
        if col == "jGround_kms" and n == 4:
            continue
        k = np.argsort(v)
        rows.append(
            [
                n,
                col,
                *np.interp(
                    [0.025, 0.16, 0.5, 0.84, 0.975], a[k, -1].cumsum() / 2, v[k]
                ),
            ]
        )
pd.DataFrame(
    rows, columns=["BH", "parameter", "p025", "p16", "median", "p84", "p975"]
).to_csv("credible.csv", index=False)
