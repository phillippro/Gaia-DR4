import pandas as pd, numpy as np

a = pd.read_csv("refs.csv")
b = pd.read_csv("colors.csv")
w = pd.read_csv("training.csv")
d = pd.read_parquet("training.parquet")
assert len(w) == 1000 == d.id.nunique()
assert a.id.nunique() == 16606 and a.excluded.sum() == 3
assert not set(w.id) & set(b.source_id)
assert not set(a[~a.excluded].id) & set(b.source_id)
assert not d.duplicated(["id", "transit"]).any()
g = d[["g" + str(i) for i in range(13)]]
assert np.allclose(g.sum(1), 1)
assert np.min(np.sort(g.groupby(d.id).sum(), axis=1)[:, -2]) >= 3 - 1e-12
print(
    len(w),
    len(d),
    len(set(a.id) & set(w.id)),
    len(set(w.id) - set(a.id)),
    w.G.min(),
    w.G.max(),
)
print("gate-color", w.c.min(), w.c.max(), a.c.isna().sum())
print("range", b.G.min(), b.G.max(), b.c.min(), b.c.max())
print("in sample detected", pd.read_csv("visits.csv.gz").source_id.nunique())
print("G bins", w.G.round().value_counts().sort_index())
