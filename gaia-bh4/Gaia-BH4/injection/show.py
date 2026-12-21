import pandas as pd, sys

for n in [22, 4]:
    try:
        d = pd.read_csv(f"grid{n}.csv")
    except:
        continue
    for e in d.e_override.unique():
        z = d[(d.e_override == e) & (d.strategy == "target")]
        print(n, e)
        for s, b in z.groupby("sigma_ms"):
            print(
                int(s),
                *[
                    (" ".join(f"{a.seasons}/{a.N}" for a in g.itertuples()) or "-")
                    for g in [
                        b[(b.expected >= 0.9) & (b.visits_per_season == 10)].head(1),
                        b[b.expected >= 0.9].sort_values(["N", "seasons"]).head(1),
                        b[b.expected >= 0.9].sort_values(["seasons", "N"]).head(1),
                        b[(b.expected >= 0.9) & (b.seasons == 10)].head(1),
                    ]
                ],
            )
