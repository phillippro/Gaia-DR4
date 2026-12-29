import pandas as pd, numpy as np

a = pd.read_csv("joint.csv")
f = pd.read_csv("fits.csv")
d = pd.read_csv("visits.csv.gz")
assert (
    d.source_id.nunique() == 97 == len(a)
    and len(d) == 8757
    and not d.duplicated(["source_id", "transit_id"]).any()
)
assert len(f) == 435 and not f.duplicated(["source_id", "cat", "model"]).any()
assert np.allclose(d[["g" + str(i) for i in range(13)]].sum(1), 1)
assert np.allclose(a.loc[a.ng0 == 0, "bic1"], a.loc[a.ng0 == 0, "bic2"])
assert not a.approx.any()
print(
    "checks passed",
    a.ng0.value_counts(),
    a.groupby("core")[["drop", "gate_drop"]].median(),
)
q = pd.read_csv("local.csv")
print("local", q.success.sum(), q.edge.sum(), q.groupby("model").bic.median())
q = q.pivot(index="source_id", columns="model", values="bic")
print(q.loc[a[a.core].source_id].round(2))
print(
    a[(a.bic0 > 10) & (a.bic2 <= 10)][
        ["source_id", "P", "bic0", "bic1", "bic2", "clean"]
    ]
)
print("reverse", a[(a.bic0 <= 10) & (a.bic2 > 10)].source_id.tolist())
print(
    "mass cross",
    sum((a.mass0 < 13) & (a.mass2 >= 13)),
    sum((a.mass0 >= 13) & (a.mass2 < 13)),
)
print("model check", np.median(abs(a.mass0 / a.mass - 1)), np.median(abs(a.i0 - a.inc)))
s = pd.read_parquet("injections.parquet")
assert len(s) == 116400 and s.source_id.nunique() == 97
print("det", s[["det0", "det1", "det2"]].mean())
print("bootstrap", a[a.near][["source_id", "mass162", "mass842", "i162", "i842"]])
print(
    "local threshold",
    ((q[0] > 10) & (q[2] <= 10)).sum(),
    q[(q[0] > 10) & (q[2] <= 10)].index.to_list(),
)
