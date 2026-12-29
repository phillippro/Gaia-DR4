from pathlib import Path
import numpy as np, pandas as pd

d = pd.read_csv("dyn.csv")
x = pd.read_csv("rv.csv")
assert len(d) == 172 and len(x) == 169
assert len(pd.read_csv("activity.csv")) == 46
assert len(pd.read_csv("published.csv")) == 139
assert sum(x.inst.isin(["E23", "E25"])) == 46
assert sum(x.inst == "G") == 24
for f in ["limits", "limitsA", "limitsB"]:
    a = pd.read_csv(f + ".csv")
    assert len(a) == 84
    print(f, a[a.case == "stable"][["P", "M90", "M95"]].round(2).to_string(index=False))
assert all(
    np.isfinite(np.load("posterior%d.npz" % j)["chain"]).all() for j in [-1, 0, 1, 2]
)
