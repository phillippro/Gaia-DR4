import numpy as np, pandas as pd, glob
from pathlib import Path


def limits(files, dest):
    d = pd.read_csv("dyn.csv")
    s = d[d.years == 1000].rename(columns={"P": "bin"})
    assert len(s) == 168
    X = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    x = X.merge(
        s[["bin", "I", "e", "state"]], on=["bin", "I", "e"], validate="many_to_one"
    )
    a = x.I.to_numpy()
    x["weight"] = np.cos(np.deg2rad(np.maximum(a - 15, 0))) - np.cos(
        np.deg2rad(np.minimum(a + 15, 180))
    )
    rows = []
    curves = []
    for k, sub in [
        ("stable", x[x.state == "survive"]),
        ("coplanar", x[x.I == 0]),
        ("raw", x),
        ("circ", x[(x.e == 0) & (x.state == "survive")]),
        ("ecc", x[(x.e > 0) & (x.state == "survive")]),
        ("gaussian", x[(x.trial % 2 == 0) & (x.state == "survive")]),
        ("sign", x[(x.trial % 2 == 1) & (x.state == "survive")]),
    ]:
        for P, g in sub.groupby("bin"):
            yy = []
            mm = []
            for m, u in g.groupby("mass"):
                r = np.average(u.recovered, weights=u.weight)
                yy.append(r)
                mm.append(m)
                curves.append([k, P, m, r, len(u)])
            # Lower monotone envelope: require sustained recovery above the target.
            y = np.minimum.accumulate(yy[::-1])[::-1]

            def lim(v):
                if max(y) < v:
                    return np.nan
                j = np.argmax(y >= v)
                if j == 0:
                    return mm[0]
                return np.exp(np.interp(v, y[j - 1 : j + 1], np.log(mm[j - 1 : j + 1])))

            rows.append([k, P, *[lim(t) for t in [0.5, 0.9, 0.95]], yy[-1]])
    out = pd.DataFrame(rows, columns="case P M50 M90 M95 C300".split())
    out.to_csv(dest + ".csv", index=False)
    pd.DataFrame(curves, columns="case P mass recovery n".split()).to_csv(
        dest + "_grid.csv", index=False
    )
    print(out[out.case.isin(["stable", "coplanar"])].round(2).to_string(index=False))


if __name__ == "__main__":
    limits(glob.glob("trials/*.csv.gz"), "limits")
