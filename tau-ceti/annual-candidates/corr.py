import numpy as np, pandas as pd
from scipy.stats import rankdata
from astropy_healpix import HEALPix
from pathlib import Path

a = pd.read_csv("targets.csv").sort_values("cat")
if Path("visits.csv.gz").exists():
    v = pd.read_csv("visits.csv.gz").groupby("source_id").first()
    for k in ["ra", "dec"]:
        a[k] = a.source_id.map(v[k]).fillna(a[k])
a["approx"] = a.ra.isna()
l, b = HEALPix(nside=4096, order="nested").healpix_to_lonlat(
    a.source_id.to_numpy() >> 35
)
ra, dec = np.radians(a.ra.fillna(pd.Series(l.deg, index=a.index))), np.radians(
    a.dec.fillna(pd.Series(b.deg, index=a.index))
)
ob = np.deg2rad(23.4392911)
a["x"] = abs(np.sin(dec) * np.cos(ob) - np.cos(dec) * np.sin(ob) * np.sin(ra))
a["y"] = abs(np.cos(np.radians(a.inc)))
a["beta_abs"] = np.degrees(np.arcsin(a.x))
a["distance"] = abs(a.y - a.x)
a.to_csv("geometry.csv", index=False)
rng = np.random.default_rng(420)


def unit(x):
    x = rankdata(x)
    return (x - x.mean()) / np.linalg.norm(x - x.mean())


out = []
for cat, d in [
    ("NSS", a[a.cat == "n"]),
    ("OO", a[a.cat == "o"]),
    ("joint", a.drop_duplicates("source_id")),
    ("OO_first", a.iloc[::-1].drop_duplicates("source_id")),
]:
    for name, t in [
        ("all", d),
        ("core", d[d.P.between(345, 385)]),
        ("side", d[~d.P.between(345, 385)]),
        ("clean", d[d.clean]),
    ]:
        x, y = t.x.to_numpy(), t.y.to_numpy()
        n = len(x)
        idx = rng.random((20000, n)).argsort(axis=1)
        r = unit(x) @ unit(y)
        rp = unit(y)[idx] @ unit(x)
        diff = abs(x - y)
        dp = abs(x - y[idx])
        frac = (diff < 0.1).sum()
        boot = rng.integers(n, size=(3000, n))

        def z(q):
            u = rankdata(q[boot], axis=1)
            return (u - u.mean(1, keepdims=True)) / np.maximum(
                np.std(u, axis=1, keepdims=True), 1e-8
            )

        lo, hi = np.percentile((z(x) * z(y)).mean(1), [2.5, 97.5])
        p = lambda test: (1 + test.sum()) / 20001
        out.append(
            [
                cat,
                name,
                n,
                r,
                lo,
                hi,
                p(abs(rp) >= abs(r) - 1e-12),
                diff.mean(),
                p(dp.mean(1) <= diff.mean() + 1e-12),
                frac,
                (dp < 0.1).sum(1).mean(),
                p((dp < 0.1).sum(1) >= frac),
            ]
        )
res = pd.DataFrame(
    out, columns="cat window n rho lo hi p_two mad p_close n01 expected p01".split()
)
print(res.round(3).to_string(index=False))
res.to_csv("corr.csv", index=False)
tests = []
for name, v in [
    ("OO_flag0", a[(a.cat == "o") & (a.flag == 0)]),
    ("NSS_Orbital", a[(a.cat == "n") & (a.n_solution == "Orbital")]),
    ("core", a.drop_duplicates("source_id").loc[lambda x: x.P.between(345, 385)]),
]:
    x = v.x.to_numpy()
    y = v.y.to_numpy()
    idx = rng.random((30000, len(x))).argsort(axis=1)
    r = unit(x) @ unit(y)
    p2 = (1 + (abs(unit(y)[idx] @ unit(x)) >= abs(r) - 1e-12).sum()) / 30001
    for tol in [0.05, 0.075, 0.10, 0.125, 0.15, 0.20]:
        obs = (abs(y - x) < tol).sum()
        test = (abs(y[idx] - x) < tol).sum(1)
        tests.append(
            [
                name,
                len(x),
                r,
                p2,
                tol,
                obs,
                test.mean(),
                (1 + (test >= obs).sum()) / 30001,
            ]
        )
pd.DataFrame(tests, columns="name n rho p_two tol obs exp p1".split()).to_csv(
    "sensitivity.csv", index=False
)
