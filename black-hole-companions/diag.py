from scan import *

L = []
for i, h in df.iterrows():
    d = Path("data/" + i + ".npz")
    f = Path("chain/" + i + ".npz")
    s = Path("tests/" + i + ".npz")
    if not d.exists() or not f.exists():
        continue
    z = np.load(f)
    a = np.load(d)
    p = z["p"]
    C = z["chain"]
    c = C.reshape(-1, len(p))
    c[:, 0] = np.exp(c[:, 0])
    m = dict(
        id=i,
        name=h.origin,
        ng=int(a["ng"]),
        nh=int(a["nh"]),
        nr=int(a["nr"]),
        ext=int(a["ext"]),
        chi=float(z["chi"]),
        pl=float(z["pl"]),
        acc=float(z["acc"]),
        limit=window(h),
        proxy=h.proxy,
    )
    for j, k in enumerate(["P", "e", "M", "a", "inc", "node", "omega", "K"][: len(p)]):
        for key, v in zip(["16", "50", "84"], np.percentile(c[:, j], [16, 50, 84])):
            m[k + key] = v
    if s.exists():
        q = np.load(s)
        peaks = q["peaks"]
        det = q["det"]
        m.update(
            peak=q["pbest"][0],
            power=peaks[0],
            threshold=float(q["threshold"]),
            pgauss=(1 + sum(peaks[1:1537] >= peaks[0])) / 1537,
            pwild=(1 + sum(peaks[-512:] >= peaks[0])) / 513,
            fp=det[1025:1537].sum(),
            wild=det[-512:].sum(),
        )
        for mass, rec in zip([1, 10, 30, 70, 150, 300], q["good"].reshape(-1, 128)):
            m["n" + str(mass)] = sum(rec)
    L.append(m)
x = pd.DataFrame(L)
x.to_csv("results.csv", index=False, float_format="%.9g")
print(
    len(x), x.peak.count(), x.nr.gt(0).sum(), x.nh.gt(0).sum(), x.fp.sum(), x.wild.sum()
)
print(
    x.sort_values("pgauss")[["name", "chi", "nr", "peak", "power", "pgauss", "pwild"]]
    .head(8)
    .round(4)
    .to_string(index=False)
)
print(x.loc[x.peak.isna(), ["name", "pl", "limit"]].round(3).to_string(index=False))
