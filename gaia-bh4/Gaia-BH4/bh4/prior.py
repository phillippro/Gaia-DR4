import numpy as np, pandas as pd
from scipy.special import logsumexp

d = pd.read_csv("stats.csv")
b = d[d.par == "e"].set_index("run")
for r, c in [
    ("base71", "circ71"),
    ("base89", "circ89"),
    ("pix71", "pixcirc41"),
    ("loose71", "loosecirc41"),
    ("shared41", "sharedcirc41"),
]:
    x = np.load(r + ".npy")
    e = np.hypot(x[:, 2], x[:, 3])
    w = 0.1 / (2 * e)
    ix = e.argsort()
    val = b.loc[c, "logZ_rel"] - b.loc[r, "logZ_rel"]
    print(
        r,
        np.exp(val),
        np.exp(val) / w.mean(),
        np.interp([0.5, 0.95], np.cumsum(w[ix]) / w.sum(), e[ix]),
        (e > 0.031).mean(),
        w.sum() ** 2 / (w @ w),
    )
