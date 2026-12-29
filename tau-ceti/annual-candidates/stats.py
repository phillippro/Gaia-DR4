from injection import *

V = pd.read_csv("visits.csv.gz")
a = pd.read_csv("geometry.csv")
f = pd.read_csv("fits.csv")
z = pd.read_parquet("injections.parquet")
null = pd.read_csv("null.csv")
print("FPR", null.groupby("model").FPR.mean())
full = a.merge(
    f.pivot(
        index=["source_id", "cat"],
        columns="model",
        values=[
            "bic",
            "mass",
            "i",
            "plx",
            "offset",
            "mass16",
            "mass84",
            "i16",
            "i84",
            "ng",
            "N",
            "rms",
        ],
    )
    .pipe(lambda x: x.set_axis([k + str(j) for k, j in x.columns], axis=1))
    .reset_index(),
    on=["source_id", "cat"],
)
d = full.drop_duplicates("source_id").copy()
for sid, g in V.groupby("source_id"):
    if sid not in d.source_id.values:
        continue
    for j, X in enumerate(matrices(g)[0]):
        peak, period = projector(g, X)(g.y.values[:, None])
        cut = null[(null.source_id == sid) & (null.model == j)].threshold.iloc[0]
        d.loc[d.source_id == sid, "blind" + str(j)] = int(peak[0] > cut)
        d.loc[d.source_id == sid, "best" + str(j)] = period[0]
d["core"] = d.P.between(345, 385)
d["near"] = d.core & (d.distance < 0.1)
d["drop"] = d.bic0 - d.bic1
d["gate_drop"] = d.bic1 - d.bic2
d.to_csv("joint.csv", index=False)
full.to_csv("catalogue_fits.csv", index=False)
summ = []
for name, v in [
    ("NSS", full[full.cat == "n"]),
    ("OO", full[full.cat == "o"]),
    ("joint", d),
    ("core", d[d.core]),
    ("side", d[~d.core]),
    ("gate", d[d.ng0 > 0]),
    ("clean", d[d.clean]),
]:
    for j in range(3):
        y = v["bic" + str(j)]
        dm = v["mass" + str(j)] - v.mass0
        di = v["i" + str(j)] - v.i0
        summ.append(
            [
                name,
                j,
                len(v),
                y.median(),
                sum(y > 10),
                v["mass" + str(j)].median(),
                v["i" + str(j)].median(),
                abs(dm).median(),
                abs(di).median(),
                sum(abs(dm) > 0.3 * v.mass0),
                sum(abs(di) > 10),
                sum(v["mass" + str(j)] >= 13),
            ]
        )
s = pd.DataFrame(
    summ,
    columns="sample model N medianBIC strong mass i absDM absDi m30 i10 high".split(),
)
print(s.round(2).to_string(index=False))
s.to_csv("fit_summary.csv", index=False)
print("blind", d[["blind0", "blind1", "blind2"]].sum())
print(
    d[d.core]
    .sort_values("drop", ascending=False)[
        "source_id P distance ng0 bic0 bic1 bic2 mass0 mass1 mass2 i0 i1 i2 clean".split()
    ]
    .round(2)
    .to_string(index=False)
)
print("gate")
print(
    d.nlargest(4, "gate_drop")[
        "source_id P ng0 bic0 bic1 bic2 mass0 mass1 mass2 i0 i1 i2".split()
    ]
    .round(2)
    .to_string(index=False)
)
print("cross", d[(d.bic0 > 10) & (d.bic2 <= 10)].source_id.to_list())
rng = np.random.default_rng(2468)


def summarize(name, v):
    vals = v[["rec0", "rec1", "rec2"]].mean().values
    r = v.groupby("source_id")[["rec0", "rec1", "rec2"]].mean().values
    draws = r[rng.integers(len(r), size=(4000, len(r)))].mean(1)
    ci = np.percentile(np.diff(draws, axis=1), [2.5, 97.5], axis=0).T.flatten()
    return [name, len(v), *vals, *np.diff(vals), *ci]


s = pd.DataFrame(
    [
        summarize(k, v)
        for k, v in [
            ("all", z),
            ("gate", z[z.gate]),
            ("core", z[z.P.between(345, 385)]),
            ("side", z[~z.P.between(345, 385)]),
        ]
        + list(z.groupby("mass"))
    ],
    columns="sample n base AL gate deltaAL deltaG AL_lo AL_hi G_lo G_hi".split(),
)
print(s.round(5).to_string(index=False))
s.to_csv("efficiency.csv", index=False)
z.groupby(pd.cut(z.P, np.arange(300, 451, 10)), observed=True)[
    ["rec0", "rec1", "rec2"]
].mean().to_csv("bins.csv")
