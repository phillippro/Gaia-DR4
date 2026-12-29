import pandas as pd, numpy as np, glob

a = pd.concat(
    [
        pd.read_parquet(f)
        for f in sorted(glob.glob("../raw/Open*/validation/control*.parquet"))
    ]
).rename(columns={"phot_g_mean_mag": "G", "bp_rp": "c"})
d = a[
    ~a.source_id.isin(
        set(pd.read_csv("../merged.csv").id)
        | set(pd.read_csv("../al/geometry.csv").source_id)
    )
    & a.c.notna()
].copy()
d = d[d.G.between(6.3, 12.4)]
d["bin"] = d.G.round()
d = (
    d.assign(dist=abs(d.G - d.bin))
    .sort_values("dist")
    .groupby("bin")
    .head(350)
    .sample(frac=1, random_state=731)
)
d[["source_id", "G", "c"]].to_csv("ctrl.csv", index=False)
