from scan import *

x = pd.read_csv("results.csv", dtype={"id": str}).set_index("id")
records = []
for typ in ["tests", "outer"]:
    for f in sorted(Path(typ).glob("*.npz")):
        i = f.stem
        z = np.load(f)
        p = z["peaks"]
        v = z["det"]
        P = z["P"]
        m = z["mass"] * 1047.35
        w = z["good"]
        for mass in [1, 10, 30, 70, 150, 300]:
            choose = np.isclose(m, mass)
            records.append(
                [
                    i,
                    df.loc[i].origin,
                    typ,
                    1 / z["freq"][-1],
                    1 / z["freq"][0],
                    z["pbest"][0],
                    p[0],
                    float(z["threshold"]),
                    sum(v[1025:1537]),
                    sum(v[-512:]),
                    (1 + sum(p[1:1537] >= p[0])) / 1537,
                    (1 + sum(p[-512:] >= p[0])) / 513,
                    mass,
                    choose.sum(),
                    v[1537:-512][choose].sum(),
                    w[choose].sum(),
                ]
            )
y = pd.DataFrame(
    records,
    columns="id name mode minP maxP peak power cut FP wild pg pw mass n detected recovered".split(),
)
y.to_csv("sensitivity.csv", index=False, float_format="%.9g")
for k, g in y.groupby("mode"):
    t = g[g.mass == 1]
    print(
        k,
        len(t),
        t.FP.sum(),
        t.wild.sum(),
        (t.power > t.cut).sum(),
        (t.pw < 0.01).sum(),
    )
    print(
        t[t.power > t.cut][["id", "name", "peak", "pg", "pw"]]
        .round(4)
        .to_string(index=False)
    )
    print(g.groupby("mass").recovered.mean() / 1.28)
print(
    x[["ng", "nh", "nr", "ext"]].sum(),
    (x.nr > 0).sum(),
    ((x.nr > 0) & (x.nh > 0)).sum(),
)
