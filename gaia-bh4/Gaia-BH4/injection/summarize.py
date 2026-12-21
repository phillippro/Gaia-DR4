import pandas as pd, numpy as np

d = pd.concat([pd.read_csv(f"year{i}.csv") for i in [4, 22]])
G = ["BH", "strategy", "e_override", "sigma_ms"]
rows = []
for key, g in d.groupby(G):

    def first(col, v):
        z = g[g[col] >= v]
        return z.seasons.min() if len(z) else np.nan

    rows.append(
        [
            *key,
            first("expected", 0.5),
            first("expected", 0.9),
            first("recovered", 0.9),
            *g[g.seasons == 10][["recovered", "expected", "sn50"]].values[0],
        ]
    )
b = pd.DataFrame(rows, columns=G + ["Y50", "Y90", "Y90_MC", "MC10", "p10", "SN10"])
b.to_csv("threshold.csv", index=False)
print(b[b.BH == 22].round(3).to_string(index=False))
print(
    b[(b.BH == 4) & (b.strategy == "target")].pivot(
        index="sigma_ms", columns="e_override", values="Y90"
    )
)
print(
    b[(b.BH == 4) & (b.strategy == "target") & (b.e_override == 0)]
    .round(3)
    .to_string(index=False)
)
